"""Python reader for settings.tsv -- the same tool-parameter settings settings.sh gives the shell
scripts, so the full-1M and gradient benchmarks can never disagree about what a setting means."""
import os

SETTINGS_TSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "settings.tsv")

# Scorer/plot display labels of the tools whose result depends on the setting. Every other tool
# runs under moderate only, since its result is the same at every setting.
SETTING_TOOL_LABELS = {"Duplo", "TLS", "TLS-BLAT", "Clumpify", "CD-HIT-DUP", "dupaway"}


def load_settings(path=SETTINGS_TSV):
    """{setting: {column: value-as-string}} in file order."""
    out, hdr = {}, None
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            cols = ln.rstrip("\n").split("\t")
            if hdr is None:
                hdr = cols
                continue
            out[cols[0]] = dict(zip(hdr[1:], cols[1:]))
    return out


def get_setting(name, path=SETTINGS_TSV):
    s = load_settings(path)
    if name not in s:
        raise SystemExit(f"unknown setting '{name}'; {path} defines: {', '.join(s)}")
    return s[name]
