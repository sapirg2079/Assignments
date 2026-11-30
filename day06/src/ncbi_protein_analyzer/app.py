from __future__ import annotations

import tkinter as tk

from .config import load_config
from .gui import ProteinAnalyzerApp


def main() -> None:
    config = load_config()
    root = tk.Tk()
    ProteinAnalyzerApp(root, config=config)
    root.mainloop()


if __name__ == "__main__":
    main()