"""Self-contained vector charts with no external resources."""

from html import escape


def start(title, subtitle, height):
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 {height}" role="img" aria-labelledby="title desc">',
        f'<title id="title">{escape(title)}</title><desc id="desc">{escape(subtitle)}</desc>',
        f'<rect width="880" height="{height}" rx="12" fill="#f6f9fb"/>',
        '<g font-family="Arial, Helvetica, sans-serif" fill="#132e43">',
        f'<text x="32" y="44" font-size="26" font-weight="bold">{escape(title)}</text>',
        f'<text x="32" y="75" font-size="18" fill="#446478">{escape(subtitle)}</text>',
    ]


def finish(parts, footer, height):
    parts.append(
        f'<text x="32" y="{height - 25}" font-size="16" fill="#426077">{escape(footer)}</text></g></svg>'
    )
    return "\n".join(parts) + "\n"


def count_plot(title, subtitle, rows, scale, mark, footer):
    height = 162 + len(rows) * 52
    p = start(title, subtitle, height)
    for i, (label, n) in enumerate(rows):
        y = 116 + i * 52
        color = (
            "#a44920"
            if "observed" in label or (mark is not None and n > mark)
            else "#007768"
        )
        p.extend(
            [
                f'<text x="32" y="{y + 6}" font-size="18">{escape(label)}</text>',
                f'<rect x="243" y="{y - 12}" width="511" height="24" rx="3" fill="#e0ebee"/>',
                f'<rect x="243" y="{y - 12}" width="{511 * n / scale:.2f}" height="24" rx="1" fill="{color}"/>',
                f'<text x="844" y="{y + 6}" text-anchor="end" font-size="19" font-weight="bold">{n:,}</text>',
            ]
        )
    if mark is not None:
        p.append(
            f'<path d="M {243 + mark * 511 / scale:.2f} 92 v {len(rows) * 52}" stroke="#122c40" stroke-width="2" stroke-dasharray="5 3"/>'
        )
    return finish(p, footer, height)


def interval_plot(rows):
    p = start(
        "Visible lesions in the mouse cohort",
        "Sham minus colonized  /  Mean difference and approximate 95% interval",
        385,
    )

    def scale(x):
        return 316 + x * 29

    for k in range(0, 11, 2):
        x = scale(k)
        p.extend(
            [
                f'<path d="M{x} 96v198" stroke="{"#556a78" if k == 0 else "#ccdae1"}" stroke-width="1.5"/>',
                f'<text x="{x}" y="318" font-size="16" text-anchor="middle">{k}</text>',
            ]
        )
    for i, (s, m, lo, hi) in enumerate(rows):
        y = 119 + 50 * i
        color = "#a44920" if lo < 0 else "#007768"
        p.extend(
            [
                f'<text x="32" y="{y + 6}" font-size="18">{escape(s)}</text>',
                f'<path d="M{scale(lo):.2f} {y}H{scale(hi):.2f}" stroke="{color}" stroke-width="4"/>',
                f'<circle cx="{scale(m):.2f}" cy="{y}" r="7" fill="{color}"/>',
                f'<text x="848" y="{y + 6}" font-size="18" text-anchor="end">{m:.2f}  ({lo:.2f} to {hi:.2f})</text>',
            ]
        )
    return finish(
        p,
        "The same 20 mice contribute to every row. Shared follow-up varies by pair.",
        385,
    )
