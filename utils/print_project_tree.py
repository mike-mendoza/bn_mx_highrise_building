from pathlib import Path

IGNORE = {"venv", ".venv", "__pycache__", ".git", ".idea", "bn_data", "docs", "simulation_tools"}

def print_tree(path, prefix=""):
    path = Path(path)
    entries = sorted(
        [e for e in path.iterdir() if e.name not in IGNORE],
        key=lambda p: (p.is_file(), p.name.lower()),
    )

    for i, entry in enumerate(entries):
        last = i == len(entries) - 1
        print(prefix + ("└── " if last else "├── ") + entry.name)
        if entry.is_dir():
            print_tree(entry, prefix + ("    " if last else "│   "))

print(Path.cwd().name)
print_tree(Path.cwd())
