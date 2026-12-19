import math
import sys
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox


def read_field(path):
    vectors = {}
    with path.open(encoding="utf-8-sig") as file:
        header = file.readline().lower().replace(",", " ").split()
        columns = [header.index(name) for name in ("x", "y", "vx", "vy")]
        for line in file:
            values = line.split()
            if values:
                x, y, vx, vy = (float(values[i]) for i in columns)
                if not all(map(math.isfinite, (x, y, vx, vy))):
                    raise ValueError
                vectors[x, y] = vx, vy

    xs = sorted({x for x, y in vectors})
    ys = sorted({y for x, y in vectors})
    if min(len(xs), len(ys)) < 2 or len(xs) * len(ys) != len(vectors):
        raise ValueError
    return xs, ys, vectors


def color(fraction):
    palette = [(57, 66, 160), (0, 133, 175), (0, 155, 123), (228, 144, 18), (201, 45, 44)]
    position = fraction * (len(palette) - 1)
    i = min(int(position), len(palette) - 2)
    return "#%02x%02x%02x" % tuple(
        round(a + (b - a) * (position - i)) for a, b in zip(palette[i], palette[i + 1])
    )


def draw(canvas, xs, ys, vectors, vmax, lx, ly):
    canvas.delete("all")
    width, height = canvas.winfo_width(), canvas.winfo_height()
    dx, dy = xs[1] - xs[0], ys[1] - ys[0]
    scale = min((width - 100) / lx, (height - 110) / ly)
    left = (width - scale * lx) / 2
    bottom = (height - 60 + scale * ly) / 2
    right, top = left + scale * lx, bottom - scale * ly
    canvas.create_rectangle(left, top, right, bottom, fill="#f7f9fc", outline="#cbd5e1")

    for i in range(5):
        f = i / 4
        canvas.create_text(left + f * lx * scale, bottom + 15, text=f"{f * lx:.4g}")
        canvas.create_text(left - 8, bottom - f * ly * scale, text=f"{f * ly:.4g}", anchor="e")
    canvas.create_text(right + 18, bottom, text="x")
    canvas.create_text(left, top - 14, text="y")

    if vmax == 0:
        canvas.create_text(width / 2, (top + bottom) / 2, text="Скорость равна нулю")
        return

    # Прореживаем сетку так, чтобы стрелки оставались различимыми при изменении окна.
    sx = max(1, round(20 / (dx * scale)))
    sy = max(1, round(20 / (dy * scale)))
    spacing = min(sx * dx, sy * dy) * scale
    for y in ys[sy // 2::sy]:
        for x in xs[sx // 2::sx]:
            vx, vy = vectors[x, y]
            speed = math.hypot(vx, vy)
            if speed == 0:
                continue
            px = left + x * scale
            py = bottom - y * scale
            fraction = speed / vmax
            length = spacing * (0.35 + 0.55 * fraction)
            u, v = vx / speed * length / 2, -vy / speed * length / 2
            canvas.create_line(px - u, py - v, px + u, py + v, fill=color(fraction),
                               width=2, arrow=tk.LAST, arrowshape=(5, 6, 2))

    bar = min(400, width - 150)
    start = (width - bar) / 2
    canvas.create_text(start - 12, height - 44, text="|v|", anchor="e")
    for i in range(bar):
        canvas.create_line(start + i, height - 49, start + i, height - 39, fill=color(i / (bar - 1)))
    for i in range(5):
        canvas.create_text(start + bar * i / 4, height - 22, text=f"{vmax * i / 4:.3g}")


def main():
    root = tk.Tk()
    root.withdraw()
    filename = sys.argv[1] if len(sys.argv) > 1 else ""
    if not filename:
        filename = filedialog.askopenfilename(title="Выберите поле скорости",
                                              filetypes=[("Файлы полей", "*.txt"), ("Все файлы", "*.*")])
    if not filename:
        return

    path = Path(filename)
    try:
        xs, ys, vectors = read_field(path)
    except OSError as error:
        messagebox.showerror("Не удалось открыть файл", str(error))
        return
    except (ValueError, IndexError):
        messagebox.showerror("Не удалось прочитать поле",
                             f"{path.name}\nОжидается двумерная сетка со столбцами x, y, vx, vy.")
        return

    vmax = max(math.hypot(vx, vy) for vx, vy in vectors.values())
    root.title(f"Поле скорости — {path.name}  ({len(xs)} × {len(ys)})")
    root.minsize(480, 300)
    # Отступ от каждой границы равен половине шага для FV и нулю для FD.
    lx, ly = xs[-1] + xs[0], ys[-1] + ys[0]
    ratio = lx / ly
    width = min(1100, root.winfo_screenwidth() - 100, int(580 * ratio) + 100)
    height = min(root.winfo_screenheight() - 130, int((width - 100) / ratio) + 110)
    canvas = tk.Canvas(root, width=width, height=height, bg="white", highlightthickness=0)
    canvas.pack(fill="both", expand=True)
    canvas.bind("<Configure>", lambda event: draw(canvas, xs, ys, vectors, vmax, lx, ly))
    root.deiconify()
    root.mainloop()


if __name__ == "__main__":
    main()
