#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "ase",
#   "chemparseplot>=1.6.1,<2",
#   "click",
#   "eon-schema>=0.2.3",
#   "numpy",
#   "rgpycrumbs[eon]>=1.10.4,<2",
# ]
# ///

"""
Static handover from a nudged elastic band to a dimer.

This is the single-switch protocol of Asgeirsson et al. (J. Chem. Theory
Comput. 17, 4929 (2021), doi:10.1021/acs.jctc.1c00462), against which OCI-NEB is
compared:

  neb    relax a climbing-image band only until its forces fall below a loose
         fixed threshold (0.01 Ha/Bohr = 0.514221 eV/A)
  dimer  leave the band for good and converge a dimer from its highest maximum,
         with the band tangent as the first guess of the unstable mode

OCI-NEB differs in both respects. It hands over at a threshold relative to the
initial force, and it goes back to the band when the mode of the dimer turns
away from the tangent.

Each command makes one eOn run. The settings come from an eOn INI file. The
model and the device are options, because they depend on the machine.
"""

import re
import shutil
import subprocess
from pathlib import Path

import ase.io
import click
import numpy as np
from ase.geometry import find_mic
from chemparseplot.parse.eon.saddle_search import EONSaddleStatus
from eon_schema.config import read_ini
from eon_schema.jobs import results_dat_to_dict
from rgpycrumbs.eon.helpers import write_eon_config

PEAK_MODE = re.compile(r"peak(\d+)_mode\.dat")

# eOn prints the position of a maximum along the band with 6 decimals. Rebuilt
# from it, the geometry of a peak is off by at most 0.5e-6 of the distance
# between two images, which is a few Angstrom.
PEAK_MATCH = 1e-4


def start_run(run_dir: Path, config: Path, model: Path | None, device: str | None):
    """Empty `run_dir`, write its config.ini and return the settings."""
    settings = read_ini(config)
    if model or device:
        potential = settings.get("Potential", {}).get("potential", "").lower()
        if potential != "metatomic":
            raise click.UsageError(
                f"--model and --device need the metatomic potential, {config} has "
                f"{potential or 'none'}"
            )
        metatomic = settings.setdefault("Metatomic", {})
        if model:
            metatomic["model_path"] = str(model.resolve())
        if device:
            metatomic["device"] = device

    if run_dir.is_dir() and any(run_dir.iterdir()):
        if not (run_dir / "config.ini").is_file():
            raise click.ClickException(
                f"{run_dir} is not empty and holds no eOn run; not deleting it"
            )
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    write_eon_config(run_dir, settings)
    return settings


def run_client(run_dir: Path) -> dict:
    """Run eonclient in `run_dir` and return the contents of results.dat."""
    try:
        subprocess.run(["eonclient"], cwd=run_dir, check=True)
    except FileNotFoundError as err:
        raise click.ClickException("eonclient is not on PATH") from err
    except subprocess.CalledProcessError as err:
        raise click.ClickException(
            f"eonclient failed in {run_dir} (exit code {err.returncode})"
        ) from err
    results = run_dir / "results.dat"
    if not results.is_file():
        raise click.ClickException(f"eonclient wrote no results.dat in {run_dir}")
    return results_dat_to_dict(results.read_text())


def peak_numbers(neb_dir: Path) -> list[int]:
    """Numbers of the peakNN_{pos.con,mode.dat} files of an eOn band."""
    found = (PEAK_MODE.fullmatch(path.name) for path in neb_dir.glob("peak*_mode.dat"))
    return sorted(int(match.group(1)) for match in found if match)


def highest_peak(neb_dir: Path) -> int:
    """Number of the peak at the highest maximum of the band.

    eOn numbers the maxima along the path, so that peak00 can be a small bump
    next to the reactant. It writes the position and energy of each extremum of
    its spline through the band, but not which peak file belongs to it. The
    files are therefore compared with the geometry at the highest extremum.
    """
    results = results_dat_to_dict((neb_dir / "results.dat").read_text())
    top = max(
        range(results["number_of_extrema"]),
        key=lambda i: results[f"extremum{i}_energy"],
    )
    left, fraction = divmod(results[f"extremum{top}_position"], 1)
    band = ase.io.read(neb_dir / "neb.con", index=":")
    before, after = band[int(left)], band[min(int(left) + 1, len(band) - 1)]
    # Every cell of eOn is periodic, although ASE reads its files as if none were
    step, _ = find_mic(after.positions - before.positions, before.cell, pbc=True)
    expected = before.positions + fraction * step

    for number in peak_numbers(neb_dir):
        peak = ase.io.read(neb_dir / f"peak{number:02d}_pos.con")
        delta, _ = find_mic(peak.positions - expected, before.cell, pbc=True)
        if np.abs(delta).max() < PEAK_MATCH:
            return number
    raise click.ClickException(
        f"No peak file in {neb_dir} matches the highest maximum of the band"
    )


def seed_dimer(neb_dir: Path, number: int, displacement: float, run_dir: Path):
    """Write the start of a dimer at a peak of the band.

    eOn starts at displacement.con with the mode in direction.dat, and takes
    pos.con as the reference of the energy.
    """
    peak_file = neb_dir / f"peak{number:02d}_pos.con"
    peak = ase.io.read(peak_file)
    mode = np.loadtxt(neb_dir / f"peak{number:02d}_mode.dat", ndmin=2)
    if mode.shape != peak.positions.shape:
        raise click.ClickException(
            f"The mode of peak {number} has {len(mode)} rows for {len(peak)} atoms"
        )
    shutil.copyfile(peak_file, run_dir / "pos.con")
    np.savetxt(run_dir / "direction.dat", mode, fmt="%12.8f")

    displaced = peak.copy()
    displaced.positions += displacement * mode
    ase.io.write(run_dir / "displacement.con", displaced)
    # ASE groups the atoms by element. The rows of the mode would then belong to
    # other atoms if a file listed one element in two places.
    written = ase.io.read(run_dir / "displacement.con")
    if (written.numbers != peak.numbers).any():
        raise click.ClickException(
            f"{peak_file} does not list the atoms element by element"
        )


@click.group()
def main():
    """Run the band and the dimer of the static handover protocol."""


def run_options(command):
    """Options shared by both stages."""
    existing = click.Path(exists=True, dir_okay=False, path_type=Path)
    for option in (
        click.option(
            "--output-dir",
            type=click.Path(file_okay=False, path_type=Path),
            required=True,
            help="Run directory. A previous eOn run in it is deleted.",
        ),
        click.option("--device", help="Device of the metatomic model."),
        click.option("--model", type=existing, help="Metatomic model to use."),
        click.option("--config", type=existing, required=True, help="eOn settings."),
    ):
        command = option(command)
    return command


@main.command()
@click.option(
    "--reactant",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
)
@click.option(
    "--product",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
)
@run_options
def neb(reactant, product, config, model, device, output_dir):
    """Relax a band from REACTANT to PRODUCT to the threshold of the handover."""
    start_run(output_dir, config, model, device)
    shutil.copyfile(reactant, output_dir / "reactant.con")
    shutil.copyfile(product, output_dir / "product.con")
    results = run_client(output_dir)
    # eOn writes the peaks of a converged band only.
    if results["termination_reason"] != 0:
        raise click.ClickException(
            f"The band did not converge (termination reason "
            f"{results['termination_reason']}), so there is no peak to hand over"
        )
    if not peak_numbers(output_dir):
        raise click.ClickException("The band has no maximum to hand over")
    click.echo(f"Band: {results['total_force_calls']} force calls")


@main.command()
@click.option(
    "--neb-dir",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    required=True,
)
@click.option(
    "--peak",
    type=int,
    help="Peak to start from, in the numbering of eOn. Default: the highest.",
)
@run_options
def dimer(neb_dir, peak, config, model, device, output_dir):
    """Converge a dimer from a peak of the band in NEB_DIR."""
    peaks = peak_numbers(neb_dir)
    if not peaks:
        raise click.ClickException(f"No peak*_mode.dat in {neb_dir}")
    if peak is None:
        peak = highest_peak(neb_dir)
    elif peak not in peaks:
        raise click.UsageError(f"{neb_dir} has the peaks {peaks}, not {peak}")

    settings = start_run(output_dir, config, model, device)
    displacement = float(settings["Saddle Search"]["displace_magnitude"])
    seed_dimer(neb_dir, peak, displacement, output_dir)
    click.echo(f"Dimer from peak {peak} of {len(peaks)} in {neb_dir}")
    results = run_client(output_dir)
    # A search that fails is a result of the comparison, not an error.
    status = EONSaddleStatus.from_value(results["termination_reason"])
    click.echo(
        f"Dimer: {results['total_force_calls']} force calls, {status.description}"
    )


if __name__ == "__main__":
    main()
