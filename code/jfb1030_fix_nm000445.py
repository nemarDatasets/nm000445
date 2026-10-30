"""jfb1030 fix for nm000445 (external review by J. Gadonneix, Oct 2026). Idempotent; run from the dataset root:
    python code/jfb1030_fix_nm000445.py
README only (no data or sidecar change):
1. accelerometer units: the Spike2 header gives 'uV' for every channel, accelerometers included, and the BIDS values equal the
   Spike2 RealWave values (ratio 1.0; checked in a Voyager Job on 3 recordings, S5-G2 evidence g2ev1). The values are therefore
   the accelerometers' output voltage in uV (DC level about 1.2-1.8 V), not an acceleration; the release gives no sensitivity.
2. channel sets differ between the DBS-off and DBS-on recordings of 4 participants (names as recorded: casing FCz/Fcz,
   CP3/Cp3, CP4/Cp4 in sub-0001; contacts, EMG and online-control channels): listed per participant.
3. overlap section names the other NEMAR dataset (nm000442) and the participant mapping.
"""
import csv, os, sys

ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), ".."))
os.chdir(ROOT)
changed = []


def names(sub, acq):
    f = f"{sub}/ieeg/{sub}_task-posture_acq-{acq}_channels.tsv"
    return [r["name"] for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t")] if os.path.exists(f) else None


rowsmd = []
for sub in sorted(d for d in os.listdir(".") if d.startswith("sub-")):
    off, on = names(sub, "dbsoff"), names(sub, "dbson")
    if off is None or on is None:
        continue
    so, sn = set(off), set(on)
    case = sorted((a, b) for a in so - sn for b in sn - so if a.lower() == b.lower())
    co, cn = {a for a, _ in case}, {b for _, b in case}
    oo, nn = sorted(so - sn - co), sorted(sn - so - cn)
    if not (oo or nn or case):
        continue
    rowsmd.append(f"| {sub} | {', '.join(oo) or '-'} | {', '.join(nn) or '-'} | {', '.join(f'{a} / {b}' for a, b in case) or '-'} |")

SEC = ("\n## DBS-off vs DBS-on channel sets and accelerometer units (Oct 2026)\n\n"
       "Channel names are kept as recorded in each Spike2 file, so the two recordings of a participant can differ in channel set\n"
       "and in name casing. 8 of the 12 participants have the same channels in both recordings; the other 4 differ as follows\n"
       "(match channels by name case-insensitively, e.g. `FCz`/`Fcz`, when comparing the conditions):\n\n"
       "| participant | only in DBS-off | only in DBS-on | same channel, different casing (off / on) |\n|---|---|---|---|\n"
       + "\n".join(rowsmd) + "\n\n"
       "Accelerometer units: the Spike2 channel headers give the unit `uV` for every channel of every recording, accelerometers\n"
       "included (all channels are RealWave), and the values here equal the Spike2 values exactly (checked on the Spike2 files of\n"
       "sub-0001 DBS-off, sub-0003 DBS-off and sub-0014 DBS-on: ratio 1.0). For `Acl*`/`Acr*` the µV in channels.tsv is therefore\n"
       "the accelerometers' output voltage as recorded by the amplifier (values of about 1.2-1.8 x 10^6 µV, i.e. a DC level of\n"
       "1.2-1.8 V), not an acceleration. The release does not give the sensor's sensitivity, so the values cannot be converted to\n"
       "m/s^2; use them as relative tremor signals.\n")
rd = open("README", encoding="utf-8").read()
if "## DBS-off vs DBS-on channel sets and accelerometer units" not in rd:
    rd = rd.rstrip("\n") + "\n" + SEC
    changed.append("README")
old = """## Overlap with other datasets
The MRC BNDU dataset doi:10.5287/bodleian:ZVNyvrw7R (separate NEMAR derivative dataset) contains the 1 Hz high-passed LFP
(LFP only) of 13 of the posture recordings included here, plus pegboard and pouring recordings that are not in this dataset.
"""
new = """## Overlap with other NEMAR datasets
The MRC BNDU dataset doi:10.5287/bodleian:ZVNyvrw7R (NEMAR derivative dataset nm000442, participants ET1-ET8) contains the
1 Hz high-passed LFP (LFP only) of 13 of the posture recordings included here, plus pegboard and pouring recordings that are
not in this dataset. The 13 recordings belong to 7 participants (see Participants and participants.tsv
`et_tasks_participant`): sub-0003 = nm000442 sub-ET2, sub-0005 = sub-ET3, sub-0004 = sub-ET4 (DBS-off only),
sub-0015 = sub-ET5, sub-0014 = sub-ET6, sub-0012 = sub-ET7, sub-0006 = sub-ET8. Count these seven people, and the 13 posture
recordings, once when pooling the two datasets.
"""
if new not in rd:
    assert old in rd, "README overlap anchor not found"
    rd = rd.replace(old, new, 1)
    if "README" not in changed:
        changed.append("README")
if "README" in changed:
    open("README", "w", encoding="utf-8").write(rd)

ch = open("CHANGES", encoding="utf-8").read()
bullet = ("  - (Oct 2026, external review by J. Gadonneix) README: DBS-off vs DBS-on channel-set and casing differences per participant "
          "(names kept as recorded); accelerometer µV = sensor output voltage as in the Spike2 headers (values equal the Spike2 values, "
          "checked), not acceleration; overlap section names NEMAR nm000442 and the 7 shared participants. Data and sidecars unchanged "
          "(code/jfb1030_fix_nm000445.py).")
if bullet not in ch:
    lines = ch.split("\n"); i = 1
    while i < len(lines) and lines[i].startswith("  "):
        i += 1
    lines.insert(i, bullet); open("CHANGES", "w", encoding="utf-8").write("\n".join(lines)); changed.append("CHANGES")
print("changed:", changed if changed else "nothing (already applied)")
