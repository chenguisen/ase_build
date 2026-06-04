"""SAED and CBED simulation wrappers — pure abTEM, no tem_simulator dependency."""

import numpy as np
import abtem

from .config import CBED_KWARGS, SAED_CONFIG, SAED_CONFIG_ZN
from .utils import clear_gpu_memory


def _simulate_saed_abtem(atoms, energy_kev=300, camera_length_mm=50.0,
                         pixel_size_um=14.0, image_size=512,
                         device="gpu", slice_thickness=2.0, sampling=0.05):
    """Run a pure abTEM SAED simulation.

    Parameters
    ----------
    atoms : ase.Atoms
        Atomic structure (tilt already applied by caller).
    energy_kev : float
        Electron energy.
    camera_length_mm : float
        Camera length in mm.
    pixel_size_um : float
        Pixel size in μm.
    image_size : int
        Output image size (square).
    device : str
        ``"gpu"`` or ``"cpu"``.
    slice_thickness : float
        Potential slice thickness in Å.
    sampling : float
        Potential sampling in Å.

    Returns
    -------
    np.ndarray
        2-D SAED image.
    """
    abtem.config.set({"device": device, "fft": "numpy"})

    max_angle_mrad = image_size * 0.5 * pixel_size_um / camera_length_mm

    potential = abtem.Potential(
        atoms, slice_thickness=slice_thickness, sampling=sampling)
    plane_wave = abtem.PlaneWave(energy=energy_kev * 1e3, tilt=(0.0, 0.0))
    exit_wave = plane_wave.multislice(potential)
    exit_wave.compute()

    dp = exit_wave.diffraction_patterns()
    dp_cpu = dp.copy()
    dp_cpu.array = dp_cpu.array.get()

    cropped = dp_cpu.crop(max_angle=max_angle_mrad)
    raw = np.asarray(cropped.array)
    if raw.ndim > 2:
        raw = raw.squeeze()

    if raw.shape[0] != image_size or raw.shape[1] != image_size:
        from scipy.ndimage import zoom
        raw = zoom(raw.astype(float),
                   (image_size / raw.shape[0], image_size / raw.shape[1]),
                   order=1)
    return raw.astype(float)


def simulate_saed(atoms, crystal_cfg=None):
    """Run an SAED simulation.

    Parameters
    ----------
    atoms : ase.Atoms
        Atomic structure (tilt already applied).
    crystal_cfg : dict or None
        Configuration dict (``SAED_CONFIG`` or ``SAED_CONFIG_ZN``).
        Uses ``SAED_CONFIG`` if None.

    Returns
    -------
    np.ndarray
        2-D SAED image.
    """
    cfg = crystal_cfg or SAED_CONFIG
    return _simulate_saed_abtem(
        atoms,
        energy_kev=cfg.get("energy_kev", 300),
        camera_length_mm=cfg.get("camera_length_mm", 50.0),
        pixel_size_um=cfg.get("pixel_size_um", 14.0),
        image_size=cfg.get("image_size", 512),
        device=cfg.get("abtem_device", "gpu"),
    )


def simulate_cbed(atoms, zone_axis, sigmas=None, kwargs_override=None):
    """Run a CBED simulation via abTEM.

    Parameters
    ----------
    atoms : ase.Atoms
        Atomic structure (typically a large supercell).
    zone_axis : tuple of int
        Zone axis (h, k, l).
    sigmas : dict or None
        Thermal displacement parameters ``{element: sigma}``.
        Defaults to 0.10 for every element.
    kwargs_override : dict or None
        Additional/overriding keys for the CBED parameter dict.

    Returns
    -------
    np.ndarray
        2-D CBED image (transposed to conventional orientation).
    """
    if sigmas is None:
        sigmas = {elem: 0.10 for elem in set(atoms.get_chemical_symbols())}
    kwargs = dict(CBED_KWARGS)
    if kwargs_override:
        kwargs.update(kwargs_override)

    result = _run_cbed_abtem(atoms, sigmas=sigmas, **kwargs)
    return np.array(result).T


def _run_cbed_abtem(atoms, energy_kev=300, semiangle_cutoff_mrad=21.4,
                    max_angle_mrad="cutoff", block_direct_mrad=0.0,
                    beam_tilt_mrad=(0, 0), rotation_angle_deg=0.0,
                    sampling_angstrom=0.05, slice_thickness_angstrom=1.0,
                    exit_planes=1, frozen_phonons_configs=20, seed=42,
                    device="gpu", lazy=True, normalize=True,
                    exit_plane_index=-1, show_progress=False,
                    force_square=True, sigmas=None):
    """Low-level abTEM CBED simulation."""
    abtem.config.set({"device": device})

    potential = abtem.Potential(
        atoms, sampling=sampling_angstrom,
        slice_thickness=slice_thickness_angstrom,
        projection="infinite")

    frozen_phonons = abtem.FrozenPhonons(
        atoms, sigmas=sigmas,
        num_configs=frozen_phonons_configs)

    probe = abtem.Probe(
        energy=energy_kev * 1e3,
        semiangle_cutoff=semiangle_cutoff_mrad,
        device=device)
    probe.grid.match(potential)

    scan = abtem.GridScan()
    measurement = probe.scan(scan, [potential], frozen_phonons=frozen_phonons,
                             lazy=lazy)
    measurement.compute()

    image = measurement.integrate_over_exit_planes()
    arr = np.array(image.array)
    if arr.ndim > 2:
        arr = arr.squeeze()
    return arr


# ── Convenience: full SAED + CBED for one case ─────────────────────────


def simulate_case(bulk, hkl, label, method, sigmas=None):
    """Run a full SAED + CBED simulation for one (hkl, method) pair.

    Parameters
    ----------
    bulk : ase.Atoms
        Bulk crystal used to build slabs.
    hkl : tuple of int
        Miller indices.
    label : str
        Human-readable label (e.g. ``"110"``).
    method : {"original", "GS"}
        Orthogonalisation method.
    sigmas : dict or None
        Thermal displacement parameters.

    Returns
    -------
    dict with keys ``hkl``, ``label``, ``method``, ``rep_saed``,
    ``atoms`` (int), ``saed`` (ndarray), ``cbed`` (ndarray).
    """
    from .materials import build_replicated

    rep_saed, rep_cbed = build_replicated(bulk, hkl, method)

    saed_img = simulate_saed(rep_saed)
    cbed_img = simulate_cbed(rep_cbed, hkl, sigmas=sigmas)

    return {
        "hkl": hkl,
        "label": label,
        "method": method,
        "rep_saed": rep_saed,
        "atoms": len(rep_saed),
        "saed": np.array(saed_img),
        "cbed": cbed_img,
    }


def simulate_zn_case(bulk_zn, hkl, label, method):
    """Run SAED + CBED for Zn with GPU OOM fallback.

    Parameters are analogous to :func:`simulate_case` but use the Zn
    configuration and include a GPU-memory fallback path.
    """
    from .materials import build_replicated

    rep_saed, rep_cbed = build_replicated(bulk_zn, hkl, method)

    saed_img = simulate_saed(rep_saed, SAED_CONFIG_ZN)

    sigmas = {elem: 0.10 for elem in set(rep_cbed.get_chemical_symbols())}
    clear_gpu_memory()
    kwargs = dict(CBED_KWARGS)

    try:
        cbed_img = simulate_cbed(rep_cbed, hkl, sigmas=sigmas)
    except Exception as exc:
        if "Out of memory" not in str(exc):
            raise
        clear_gpu_memory()
        print(f"  GPU OOM for Zn {hkl}, retrying CBED on CPU")
        kwargs["device"] = "cpu"
        cbed_img = simulate_cbed(rep_cbed, hkl, sigmas=sigmas,
                                 kwargs_override=kwargs)

    clear_gpu_memory()

    return {
        "hkl": hkl,
        "label": label,
        "method": method,
        "rep_saed": rep_saed,
        "atoms": len(rep_saed),
        "saed": np.array(saed_img),
        "cbed": cbed_img,
    }
