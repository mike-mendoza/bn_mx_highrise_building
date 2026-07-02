# -*- coding: utf-8 -*-
"""
Small Matplotlib backend guard for macOS/PyCharm environments.
"""

import os
import platform


def configure_matplotlib_backend() -> None:
    """
    Use a safer Matplotlib backend on macOS before pyplot is imported.
    """
    if platform.system() != "Darwin":
        return
    if os.environ.get("MPLBACKEND"):
        return

    try:
        import matplotlib

        current_backend = matplotlib.get_backend().lower()
        if current_backend == "macosx":
            try:
                matplotlib.use("TkAgg", force=True)
            except Exception:
                matplotlib.use("Agg", force=True)
    except Exception:
        return
