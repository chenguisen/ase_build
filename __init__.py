"""
ASE Surface Slab Builder — Orthogonalization investigation tools.

Submodules
----------
orthogonalize    Gram-Schmidt and integer-n orthogonalization methods
builder          Slab construction from bulk crystals
simulate         SAED and CBED simulation wrappers
config           Shared simulation parameters
utils            Save/load/plot helpers
investigate_fcc  FCC Al case study (original vs GS)
investigate_hcp  HCP Zn verification
run_all          Entry point that runs everything and saves all results
"""

from .orthogonalize import orthogonalize_gs, orthogonalize_original
from .builder import build_base_surface, build_replicas
from .config import SAED_CONFIG, CBED_KWARGS, COMPARISON_CASES, METHODS
