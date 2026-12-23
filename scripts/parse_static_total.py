#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "ase",
#   "chemparseplot>=1.6.1,<2",
#   "click",
#   "eon-schema>=0.2.3",
#   "numpy",
#   "polars",
#   "rgpycrumbs>=1.10.4,<2",
#   "rich",
# ]
# ///

"""
Combined NEB + MMF Benchmark Tool.

Analyzes the full workflow (NEB Pre-stage + MMF/Dimer Final Stage) by:
1. Crawling for 'results.dat' files.
2. Grouping runs by System and Method.
3. Calculating cumulative metrics (Total Time, Total Force Calls).
4. Analyzing the final saddle point geometry and the distance traveled during the Dimer stage.
5. Comparing calls, barrier and saddle with the CI-NEB and OCI-NEB runs of the
   same systems, when --reference names their directory.

Energies are in eV and distances in Angstrom.
"""

import logging
import pathlib
import re
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from enum import IntEnum

import click
import numpy as np
import polars as pl
from ase import Atoms
from ase.io import read as ase_read
from chemparseplot.parse.eon.saddle_search import EONSaddleStatus
from eon_schema.jobs import results_dat_to_dict
from rich.console import Console
from rich.logging import RichHandler
from rich.progress import Progress

# --- Import User's Alignment Module ---
try:
    from rgpycrumbs.geom.api.alignment import (
        IRAConfig,
        align_structure_robust,
    )
except ImportError:
    align_structure_robust = None

# --- Configuration ---

logging.basicConfig(
    level="WARNING",
    format="%(message)s",
    handlers=[RichHandler(show_path=False)],
)

# Regex patterns
CALLS_REGEX = re.compile(r"destroyed after (\d+) calls")
# In results.dat the timings have the key first, all other lines the value
TIME_REGEX = re.compile(r"time_seconds\s+([\d.]+)")

# Runs of the benchmark to compare with, and the suffix of their columns
REFERENCE_METHODS = {"cineb": "CINEB", "mmf": "OCINEB"}


class RunStatus(IntEnum):
    """Maps EON termination codes to human-readable statuses."""

    GOOD = 0
    INIT = 1
    BAD_MAX_ITERATIONS = 2
    RUNNING = 3
    MAX_UNCERTAINTY = 4
    UNKNOWN = 999

    @classmethod
    def from_code(cls, code: str) -> "RunStatus":
        try:
            return cls(int(code))
        except (ValueError, TypeError):
            return cls.UNKNOWN


@dataclass
class SingleStageMetrics:
    """Metrics for one stage (either NEB or MMF)."""

    time_seconds: float = 0.0
    calls: int = 0
    # Energy of the saddle for a dimer, of the reactant for a band
    energy: float | None = None
    # Energy where a dimer starts
    start_energy: float | None = None
    # Highest image between the ends of a band, above its reactant
    barrier: float | None = None
    status: str = RunStatus.UNKNOWN.name
    path: pathlib.Path | None = None


@dataclass
class CombinedMetrics:
    """Aggregated metrics for a System/Method pair."""

    system: str
    method: str

    # Per-stage data
    neb: SingleStageMetrics = field(default_factory=SingleStageMetrics)
    mmf: SingleStageMetrics = field(default_factory=SingleStageMetrics)

    # Geometry (Final Saddle from MMF)
    saddle_atoms: Atoms | None = None

    # Analysis
    dimer_travel_rmsd: float | None = (
        None  # Distance from MMF start (NEB peak) to MMF finish
    )

    @property
    def total_time(self) -> float:
        return self.neb.time_seconds + self.mmf.time_seconds

    @property
    def total_calls(self) -> int:
        return self.neb.calls + self.mmf.calls

    def above_reactant(self, energy: float | None) -> float | None:
        """Energy relative to the reactant of the band."""
        if energy is None or self.neb.energy is None:
            return None
        return energy - self.neb.energy


REACTION_MAP = {
    "01": "bold('01:')~HCN*'->'*HNC",
    "02": "bold('02:')~HCCH*'->'*CCH[2]",
    "03": "bold('03:')~H[2]*CO*'->'*H[2] + CO",
    "04": "bold('04:')~CH[3]*O*'->'*CH[2]*OH",
    "05": "bold('05:')~Cyclopropyl~ring~opening",
    "06": "bold('06:')~Bicyclo1.1.0*butane*'->'*italic(trans)-butadiene",
    "08": "bold('08:')~Formyloxyethyl~1*','*2-migration",
    "09": "bold('09:')~Parent~Diels-Alder~cycloaddition",
    "10": "bold('10:')~italic(s)-tetrazine*'->'*2*HCN + N[2]",
    "11": "bold('11:')~italic(trans)-butadiene*'->'*italic(cis)-butadiene",
    "12": "bold('12:')~CH[3]*CH[3]*'->'*CH[2]*CH[2] + H[2]",
    "13": "bold('13:')~CH[3]*CH[2]*F*'->'*CH[2]*CH[2] + HF",
    "14": "bold('14:')~Acetaldehyde~keto-enol~tautomerism",
    "15": "bold('15:')~HCOCl*'->'*HCl + CO",
    "16": "bold('16:')~H[2]*O + PO[3]^-{}*'->'*H[2]*PO[4]^-{}",
    "17": "bold('17:')~CH[2]*CHCH[2]*CH[2]*CHO~Claisen~rearrangement",
    "18": "bold('18:')~SiH[2] + CH[3]*CH[3]*'->'*SiH[3]*CH[2]*CH[3]",
    "19": "bold('19:')~HNCCS*'->'*HNC + CS",
    "20": "bold('20:')~HCONH[3]^+{}*'->'*NH[4]^+{} + CO",
    "21": "bold('21:')~Acrolein~rotational~TS",
    "22": "bold('22:')~HCONHOH*'->'*HCOHNHO",
    "23": "bold('23:')~HNC + H[2]*'->'*H[2]*CNH",
    "24": "bold('24:')~H[2]*CNH*'->'*HCNH[2]",
    "25": "bold('25:')~HCNH[2]*'->'*HCN + H[2]",
}


def calculate_rmsd(atoms_a: Atoms, atoms_b: Atoms) -> float:
    """Calculates RMSD using robust alignment."""
    if not align_structure_robust or not atoms_a or not atoms_b:
        return -1.0
    try:
        mobile = atoms_b.copy()
        ref = atoms_a.copy()
        config = IRAConfig(enabled=True, kmax=1.8)
        align_structure_robust(ref, mobile, config)
        diff = ref.get_positions() - mobile.get_positions()
        return np.sqrt((diff**2).sum() / len(ref))
    except Exception:
        return -1.0


def parse_stage_metrics(results_path: pathlib.Path) -> SingleStageMetrics:
    """Extracts basic metrics from a results.dat file."""
    metrics = SingleStageMetrics(path=results_path.parent)
    txt = results_path.read_text(errors="ignore")
    values = results_dat_to_dict(txt)

    # Time
    t_match = TIME_REGEX.search(txt)
    if t_match:
        metrics.time_seconds = float(t_match.group(1))

    # Energy and status. Dimers and bands number their status differently.
    code = values.get("termination_reason")
    if values.get("job_type") == "saddle_search":
        metrics.energy = values.get("potential_energy_saddle")
        metrics.start_energy = values.get("potential_energy_reactant")
        status = EONSaddleStatus.from_value(code)
        known = status is not EONSaddleStatus.UNKNOWN
        metrics.status = status.name if known else f"CODE_{code}"
    else:
        metrics.energy = values.get("energy_reference")
        # The image that eOn writes to sp.con. The ends do not count: the product
        # can lie above the saddle point of a fragmentation.
        images = range(1, values.get("number_of_images", 0) + 1)
        metrics.barrier = max(
            (values[f"image{i}_energy"] for i in images), default=None
        )
        metrics.status = RunStatus.from_code(code).name

    # Calls, which older versions of eOn write to the log of a band only
    if "total_force_calls" in values:
        metrics.calls = values["total_force_calls"]
        return metrics
    for log in results_path.parent.glob("*.log"):
        c_match = CALLS_REGEX.search(log.read_text(errors="ignore"))
        if c_match:
            metrics.calls = int(c_match.group(1))
            break

    return metrics


def process_single_file(path: pathlib.Path):
    """Worker function to parse a file and identify its context."""
    # Case study: .../{stage}/{system}/{method}/results.dat
    # stages usually: 03_neb (or similar containing 'neb') / 04_mmf (or similar containing 'mmf')
    # Benchmark: .../{system}/neb/results.dat and .../{system}/dimer/results.dat

    try:
        parts = path.parts
        if parts[-2] in ("neb", "dimer"):
            system_name, stage_dir = parts[-3:-1]
            method_name = "static"
        else:
            stage_dir, system_name, method_name = parts[-4:-1]

        stage_type = "unknown"
        if "neb" in stage_dir.lower():
            stage_type = "neb"
        elif "mmf" in stage_dir.lower() or stage_dir == "dimer":
            stage_type = "mmf"

        metrics = parse_stage_metrics(path)
        return system_name, method_name, stage_type, metrics

    except (IndexError, ValueError):
        return None


def reference_columns(run: CombinedMetrics, reference: pathlib.Path) -> dict:
    """Calls, barrier and distance of the saddle for the runs to compare with.

    The distance is between the saddle of the dimer and the highest image of
    the band. When the barriers agree, a large one comes from soft modes.
    """
    columns = {}
    for method, label in REFERENCE_METHODS.items():
        run_dir = reference / run.system / method
        calls = barrier = rmsd = None
        if (run_dir / "results.dat").exists():
            band = parse_stage_metrics(run_dir / "results.dat")
            calls, barrier = band.calls, band.barrier
            if run.saddle_atoms:
                rmsd = calculate_rmsd(ase_read(run_dir / "sp.con"), run.saddle_atoms)
        columns[f"Calls_{label}"] = calls
        columns[f"Barrier_{label}"] = barrier
        columns[f"RMSD_{label}"] = rmsd
    return columns


@click.command()
@click.argument(
    "search_path", type=click.Path(exists=True, path_type=pathlib.Path), default="."
)
@click.option(
    "-o",
    "--output",
    type=click.Path(path_type=pathlib.Path),
    default="combined_static_results.csv",
    help="Output CSV path.",
)
@click.option(
    "--reference",
    type=click.Path(exists=True, file_okay=False, path_type=pathlib.Path),
    help="Directory with the runs {system}/cineb and {system}/mmf to compare with.",
)
def main(
    search_path: pathlib.Path, output: pathlib.Path, reference: pathlib.Path | None
):
    """
    Analyzes NEB+MMF workflows.
    Calculates Total Calls and Total Time across both stages.
    """
    # A log file has no width of its own; 80 columns would break up the table
    console = Console(width=None if sys.stdout.isatty() else 200)

    # 1. Find all results
    results_files = list(search_path.rglob("results.dat"))
    if not results_files:
        console.print("[red]No results.dat files found![/]")
        return

    console.print(f"[bold green]Parsing {len(results_files)} output files...[/]")

    # 2. Parse and Group
    # Map: (system, method) -> CombinedMetrics
    grouped_data = defaultdict(lambda: {"neb": None, "mmf": None})
    systems_seen = set()
    methods_seen = set()

    with ThreadPoolExecutor() as exc:
        futures = [exc.submit(process_single_file, p) for p in results_files]
        for f in futures:
            res = f.result()
            if res:
                system, meth, stage, metrics = res
                if stage in ["neb", "mmf"]:
                    grouped_data[(system, meth)][stage] = metrics
                    systems_seen.add(system)
                    methods_seen.add(meth)

    # 3. Aggregate and Analyze Geometry
    final_results = []

    with Progress(console=console) as progress:
        task = progress.add_task(
            "[cyan]Analyzing Combined Workflows...", total=len(grouped_data)
        )

        for (system, meth), stages in grouped_data.items():
            combined = CombinedMetrics(system=system, method=meth)

            # Populate Stages
            if stages["neb"]:
                combined.neb = stages["neb"]
            if stages["mmf"]:
                combined.mmf = stages["mmf"]

            # Geometry Analysis (Focused on MMF stage)
            if combined.mmf.path:
                # Load Saddle
                saddle_p = combined.mmf.path / "saddle.con"
                if not saddle_p.exists():
                    saddle_p = combined.mmf.path / "min.con"

                if saddle_p.exists():
                    try:
                        atoms = ase_read(saddle_p)
                        combined.saddle_atoms = atoms
                    except Exception:
                        pass

                # Load Seed (pos.con) to calc travel
                start_p = combined.mmf.path / "pos.con"
                if start_p.exists() and combined.saddle_atoms:
                    try:
                        start_atoms = ase_read(start_p)
                        combined.dimer_travel_rmsd = calculate_rmsd(
                            start_atoms, combined.saddle_atoms
                        )
                    except Exception:
                        pass

            final_results.append(combined)
            progress.advance(task)

    # 4. Export to CSV
    csv_rows = []
    for r in final_results:
        # Metadata
        natoms = len(r.saddle_atoms) if r.saddle_atoms else 0
        formula = r.saddle_atoms.get_chemical_formula() if r.saddle_atoms else "Unknown"

        # Reaction Label
        rxn_label = r.system
        prefix_match = re.match(r"^(\d+)", r.system)
        if prefix_match and prefix_match.group(1) in REACTION_MAP:
            rxn_label = REACTION_MAP[prefix_match.group(1)]

        csv_rows.append(
            {
                "System": r.system,
                "Method": r.method,
                "Reaction": rxn_label,
                "N_Atoms": natoms,
                "Formula": formula,
                # Totals
                "Total_Time_s": r.total_time,
                "Total_Calls": r.total_calls,
                # MMF Specifics (Final Result)
                "Final_Energy": r.mmf.energy,
                "Peak_Energy": r.above_reactant(r.mmf.start_energy),
                "Barrier": r.above_reactant(r.mmf.energy),
                "MMF_Status": r.mmf.status,
                "Dimer_Travel_RMSD": r.dimer_travel_rmsd,
                "MMF_Time": r.mmf.time_seconds,
                "MMF_Calls": r.mmf.calls,
                # NEB Specifics
                "NEB_Time": r.neb.time_seconds,
                "NEB_Calls": r.neb.calls,
                "NEB_Status": r.neb.status,
                **(reference_columns(r, reference) if reference else {}),
            }
        )

    df = pl.DataFrame(csv_rows)
    df = df.sort(["N_Atoms", "System"])
    df.write_csv(output, float_precision=6)

    # 5. Terminal Summary
    console.print("\n[bold]Benchmark Summary[/]")

    # Columns requested: Total Calls, Total Time, Final Convergence, Dimer Travel
    summary_cols = [
        "System",
        "Total_Time_s",
        "Total_Calls",
        "MMF_Status",
        "Barrier",
        "Dimer_Travel_RMSD",
        *(f"Barrier_{label}" for label in REFERENCE_METHODS.values()),
        *(f"RMSD_{label}" for label in REFERENCE_METHODS.values()),
    ]

    # Filter columns to ensure they exist
    summary_cols = [c for c in summary_cols if c in df.columns]

    pl.Config(tbl_rows=-1, tbl_cols=-1, tbl_width_chars=console.width)
    console.print(df.select(summary_cols))

    stats_cols = ["Total_Time_s", "Total_Calls", "Dimer_Travel_RMSD"]
    existing = [c for c in stats_cols if c in df.columns]
    summary = df.select([
        *[pl.col(c).mean().alias(f"{c}_mean") for c in existing],
        *[pl.col(c).median().alias(f"{c}_median") for c in existing],
    ])
    pl.Config(tbl_rows=-1, tbl_cols=-1, tbl_width_chars=console.width)
    console.print(summary)

    if reference:
        calls = df.select("Total_Calls", "Calls_CINEB", "Calls_OCINEB").drop_nulls()
        static, cineb, ocineb = calls.sum().row(0)
        console.print(
            f"\nForce calls over {len(calls)} systems: "
            f"static handover {static}, CI-NEB {cineb}, OCI-NEB {ocineb}"
        )

    console.print(f"\n[bold green]Full detailed metrics saved to: {output}[/]")


if __name__ == "__main__":
    main()
