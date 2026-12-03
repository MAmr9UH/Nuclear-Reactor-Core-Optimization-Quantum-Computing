"""193-assembly core geometry (standard PWR layout on a 15x15 grid with corners removed)."""
ROW_LENGTHS = [7, 11, 13, 13, 15, 15, 15, 15, 15, 15, 15, 13, 13, 11, 7]


def build_core():
    """Return (positions, edges). Cells are numbered 1..193 column by column, left to right,
    top to bottom within a column, matching the numbering style of the 37-cell core."""
    cells = set()
    for r, n in enumerate(ROW_LENGTHS):
        start = (15 - n) // 2
        for c in range(start, start + n):
            cells.add((c, r))
    ordered = sorted(cells)                      # by column, then row
    pos = {i + 1: rc for i, rc in enumerate(ordered)}
    index = {rc: i for i, rc in pos.items()}
    edges = []
    for i, (c, r) in pos.items():
        for dc, dr in ((1, 0), (0, 1)):
            j = index.get((c + dc, r + dr))
            if j is not None:
                edges.append((min(i, j), max(i, j)))
    return pos, sorted(edges)


if __name__ == "__main__":
    pos, edges = build_core()
    odd = sum(1 for c, r in pos.values() if (c + r) % 2)
    print(len(pos), "cells,", len(edges), "neighbour pairs; parity classes:", len(pos) - odd, odd)
