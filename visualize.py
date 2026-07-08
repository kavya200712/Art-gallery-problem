import matplotlib.pyplot as plt
from collections import Counter

def run():
    try:
        with open("plot.txt", "r") as f:
            raw_cases = f.read().split("GUARDS")
            if len(raw_cases) > 1:
                raw_cases = raw_cases[1:] 
    except FileNotFoundError:
        print("plot.txt not found!")
        return

    case_count = 0
    for block in raw_cases:
        if "POLYGON" not in block or "TRIANGLES" not in block:
            continue
        
        case_count += 1
        
        parts1 = block.split("POLYGON")
        guard_section = parts1[0].strip().split('\n')
        
        if "HOLES" in parts1[1]:
            poly_hole_parts = parts1[1].split("HOLES")
            poly_section = poly_hole_parts[0].strip().split('\n')
            parts2 = poly_hole_parts[1].split("TRIANGLES")
            hole_section = parts2[0].strip().split('\n')
            tri_section = parts2[1].strip().split('\n')
        else:
            parts2 = parts1[1].split("TRIANGLES")
            poly_section = parts2[0].strip().split('\n')
            tri_section = parts2[1].strip().split('\n')
            hole_section = []

        # Parse Guards
        guards = []
        for line in guard_section:
            parts = line.split()
            if not parts or (not parts[0][0].isdigit() and parts[0][0] != '-'):
                continue
            coords = list(map(float, parts))
            if len(coords) == 2: guards.append(coords)

        # Parse Polygon
        poly = []
        for line in poly_section:
            parts = line.split()
            if not parts or (not parts[0][0].isdigit() and parts[0][0] != '-'): 
                continue
            coords = list(map(float, parts))
            if len(coords) == 2: poly.append(coords)

        # Parse Holes
        holes = []
        if len(hole_section) > 0 and hole_section[0]:
            try:
                num_holes = int(hole_section[0])
                offset = 1
                for _ in range(num_holes):
                    if offset >= len(hole_section): break
                    size = int(hole_section[offset])
                    offset += 1
                    curr_hole = []
                    for _ in range(size):
                        parts = hole_section[offset].split()
                        curr_hole.append([float(parts[0]), float(parts[1])])
                        offset += 1
                    holes.append(curr_hole)
            except:
                pass

        # Parse Triangles
        tris = []
        for line in tri_section:
            parts = line.split()
            if not parts or (not parts[0][0].isdigit() and parts[0][0] != '-'): 
                continue
            coords = list(map(float, parts))
            if len(coords) == 6: tris.append(coords)

        # Plotting
        plt.figure(figsize=(10, 10))
        
        # Plot triangles
        for i, t in enumerate(tris):
            label = 'Triangles Formed' if i == 0 else None
            plt.plot([t[0], t[2], t[4], t[0]], [t[1], t[3], t[5], t[1]], 'g--', alpha=0.5, label=label)
            
        # Plot Outer Polygon boundary
        if poly:
            px = [p[0] for p in poly] + [poly[0][0]]
            py = [p[1] for p in poly] + [poly[0][1]]
            plt.plot(px, py, 'k-', linewidth=2.5, label='Outer Boundary')

        # Plot Holes
        for i, h in enumerate(holes):
            if not h: continue
            hx = [p[0] for p in h] + [h[0][0]]
            hy = [p[1] for p in h] + [h[0][1]]
            label = 'Holes' if i == 0 else None
            plt.plot(hx, hy, color='purple', linestyle='-', linewidth=2.5, label=label)

        # Plot guards
        if guards:
            gx = [g[0] for g in guards]
            gy = [g[1] for g in guards]
            plt.scatter(gx, gy, color='red', s=100, label='Point Guards', zorder=5, edgecolors='black')
        
        plt.legend(loc='upper left', bbox_to_anchor=(1.02, 1), borderaxespad=0.)

        plt.axis('equal')
        plt.title(f"Test Case {case_count}")
        plt.savefig(f"output_case_{case_count}.png", bbox_inches='tight')
        plt.close()
        print(f"Saved: output_case_{case_count}.png")

if __name__ == "__main__":
    run()