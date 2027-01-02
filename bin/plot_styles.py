"""Shared AUTOTALYS library colors for all Python plots."""

PLOT_STYLES = {
    'new_tendl': {'label': 'NEW', 'color': 'black'},
    'endfb8.1': {'label': 'ENDF/B-VIII.1', 'color': 'blue'},
    'jeff4.0': {'label': 'JEFF-4.0', 'color': 'red'},
    'jendl5.0': {'label': 'JENDL-5.0', 'color': 'green'},
    'tendl.2025': {'label': 'TENDL-2025', 'color': 'orange', 'linestyle': '--'},
}


def library_line_style(label):
    """Return Matplotlib line kwargs for a library code or displayed label."""
    style = PLOT_STYLES.get(label)
    if style is None:
        style = next((s for s in PLOT_STYLES.values() if s["label"] == label), {})
    return {"color": style.get("color"), "linestyle": style.get("linestyle", "-")}
