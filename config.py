"""Shared configuration for surface orthogonalization investigation.

All parameters are self-contained — no imports from outside this package.
"""

import os

# ---------------------------------------------------------------------------
# SAED simulation defaults
# ---------------------------------------------------------------------------
SAED_CONFIG = {
    "crystal_name": "Al",
    "material_id": "mp-134",
    "zone_axis": (1, 0, 1),
    "build_mode": "slab",
    "include_forbidden_reflections": False,
    "extinction_distance_nm": 30.0,
    "saed_atoms_repetitions": (4, 4, 10),
    "saed_atoms_orthogonalize": True,
    "saed_atoms_pad_square_cell": False,
    "applied_alpha_beta_tilt_deg": (0.0, -0.0),
    "energy_kev": 300.0,
    "camera_length_mm": 50.0,
    "pixel_size_um": 14.0,
    "max_index": 8,
    "thickness_nm": 50.0,
    "image_size": 512,
    "spot_sigma": 4.0,
    "background_level": 0.02,
    "noise_level": 0.015,
    "saed_backend": "abtem",
    "abtem_device": "gpu",
    "random_seed": 42,
    "saed_visualization_plot_vmax": 0.4,
}

# ---------------------------------------------------------------------------
# SAED config — HCP Zn
# ---------------------------------------------------------------------------
SAED_CONFIG_ZN = dict(SAED_CONFIG)
SAED_CONFIG_ZN.update({
    "crystal_name": "Zn",
    "material_id": "mp-79",
})

# ---------------------------------------------------------------------------
# CBED simulation parameters
# ---------------------------------------------------------------------------
CBED_KWARGS = dict(
    energy_kev=300,
    semiangle_cutoff_mrad=21.4,
    max_angle_mrad="cutoff",
    block_direct_mrad=0.0,
    beam_tilt_mrad=(0, 0),
    rotation_angle_deg=0.0,
    sampling_angstrom=0.05,
    slice_thickness_angstrom=1.0,
    exit_planes=1,
    frozen_phonons_configs=20,
    seed=42,
    device="gpu",
    lazy=True,
    normalize=True,
    exit_plane_index=-1,
    show_progress=False,
    force_square=True,
)

# ---------------------------------------------------------------------------
# Materials Project IDs
# ---------------------------------------------------------------------------
MATERIAL_IDS = {
    "Al": "mp-134",  # FCC aluminium
    "Zn": "mp-79",   # HCP zinc
}

# ---------------------------------------------------------------------------
# Common zone-axis cases
# ---------------------------------------------------------------------------
COMPARISON_CASES = [
    ((1, 1, 0), "110"),
    ((1, 0, 1), "101"),
]

METHODS = ["original", "GS"]

# ---------------------------------------------------------------------------
# Results directory (inside this package)
# ---------------------------------------------------------------------------
RESULTS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
