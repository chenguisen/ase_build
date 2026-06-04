"""Save / load / plot helpers used by all investigation scripts."""

import gc
import json
import os

import matplotlib.pyplot as plt
import numpy as np

try:
    import cupy
except ImportError:
    cupy = None


# ── GPU helpers ──────────────────────────────────────────────────────────────


def clear_gpu_memory():
    """Release GPU memory pools and force garbage collection."""
    gc.collect()
    if cupy is not None:
        try:
            cupy.get_default_memory_pool().free_all_blocks()
            cupy.get_default_pinned_memory_pool().free_all_blocks()
        except Exception:
            pass


def log_display_transform(image, C=1.5e5):
    """Apply log-scale display transform for CBED visualization.

    ``log(1 + image / C)`` — identical to tem_simulator.visualization.
    """
    return np.log(1.0 + image / C)


# ── File I/O ─────────────────────────────────────────────────────────────────


def ensure_dir(path):
    os.makedirs(path, exist_ok=True)
    return path


def save_npy(dir_path, name, array):
    """Save a NumPy array to ``dir_path / name`` (appends ``.npy``)."""
    path = os.path.join(dir_path, name)
    np.save(path, array)
    return path


def load_npy(dir_path, name):
    """Load a NumPy array from ``dir_path / name``."""
    return np.load(os.path.join(dir_path, name))


def save_figure(fig, dir_path, name, dpi=150, close=True):
    """Save a matplotlib Figure to a PNG and optionally close it.

    Returns the absolute path of the saved file.
    """
    path = os.path.join(dir_path, name)
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    if close:
        plt.close(fig)
    return path


def save_text(dir_path, name, text):
    """Write *text* to a UTF-8 file at ``dir_path / name``."""
    path = os.path.join(dir_path, name)
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    return path


# ── JSON encoder that handles NumPy types ────────────────────────────────────


class NumpyEncoder(json.JSONEncoder):
    """JSON encoder that converts NumPy scalars / arrays to plain Python types."""

    def default(self, obj):
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.bool_):
            return bool(obj)
        return super().default(obj)


def save_json(dir_path, name, data, indent=2):
    """Serialize *data* as pretty-printed JSON.

    NumPy types are converted transparently via :class:`NumpyEncoder`.
    """
    path = os.path.join(dir_path, name)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, cls=NumpyEncoder, indent=indent, ensure_ascii=False)
    return path


def load_json(dir_path, name):
    with open(os.path.join(dir_path, name), "r", encoding="utf-8") as f:
        return json.load(f)
