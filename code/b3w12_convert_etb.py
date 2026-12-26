"""d3-mrc-et-bilateral (MRC BNDU Cambium doi:10.60964/bndu-kshc-a492, CC BY-SA 4.0) -> raw BIDS-iEEG dataset.

Release (measured during inspection and validation): folders 0001-0015; 12 have the
raw posture-task recordings Posture_off.mat / Posture_on.mat (MATLAB v7.3; SmrData.FileName, SR, WvTits, WvData, markerData,
markerTime; written from the Spike2 .smr by the authors' SMR_File_To_Mat.m, which only scales int16 by the channel scale/offset)
and the same recordings as Spike2 .smr. Folders 0002, 0008, 0010 only have ftData_*.mat (2-s epochs, processed): not converted.
Recordings: TMSi Porti at 2048 Hz (8 folders) or TMSi Saga at 4096 Hz (4 folders); thalamic LFP (monopolar contacts and/or bipolar
pairs, names as recorded), scalp EEG, EMG, tri-axial accelerometers, force and online stimulation-control channels.
Values are written unchanged as float32 BrainVision (round-trip checked per channel); units from the Spike2 channel headers.
Only converted recordings and metadata are written. The source archive stays outside the BIDS tree.
Usage: python b3w12_convert_etb.py <work_dir> <bids_root>
"""
import glob
from pathlib import Path
import os
import re
import shutil
import struct
import sys

import h5py
import mne
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from b3w3_common import wjson, write_vhdr, wtsv  # noqa: E402

mne.set_log_level("ERROR")
W, OUT = sys.argv[1], sys.argv[2]
X = glob.glob(os.path.join(W, "extracted", "Cortico-thalmo-tremor", "BNDU*"))[0]
EEG = {"Fz", "FCz", "Fcz", "Cz", "F3", "F4", "C3", "C4", "CP3", "CP4", "Cp3", "Cp4", "Oz", "CPz", "P7", "P3", "Pz", "P4", "P8", "O1", "O2"}
EMG = {"FDI", "FleF", "FleB", "FB", "FIDL", "FLBL", "FIDR", "FLBR", "ExtL", "RflxL", "FDIL", "EMGL", "EMGR", "HaL", "HaR",
       "EML1", "EML2", "EMR1", "EMR2", "LExt", "LFle", "RExt", "RFle"}


def h5s(h, ref):
    return "".join(chr(c) for c in np.asarray(h[ref][()]).ravel())


def son_channels(path):
    """Spike2 SON (v6) file + channel headers: list of dict(title, units, kind, comment) and header info."""
    b = open(path, "rb").read(512 + 140 * 200)
    nch = struct.unpack("<h", b[30:32])[0]
    out = []
    for i in range(nch):
        o = 512 + 140 * i
        c = b[o:o + 140]
        kind = c[122]
        if kind == 0:
            continue
        pstr = lambda s: s[1:1 + min(s[0], len(s) - 1)].decode("latin1")  # noqa: E731
        out.append(dict(number=i + 1, title=pstr(c[108:118]), units=pstr(c[132:138]), kind=kind, comment=pstr(c[26:98])))
    return out


UNITS = {"uVolt": "µV", "uV": "µV", "Volt": "V", "V": "V", "mVolt": "mV", "mV": "mV"}


def ctype(t):
    if re.match(r"^[LR]\d+$", t):
        return "DBS"
    if t == "CREF":
        return "REF"
    if t in EEG:
        return "EEG"
    if t in EMG:
        return "EMG"
    if re.match(r"^Ac[lr][xyz]$", t):
        return "MISC"
    return "MISC"


def cdesc(t, sr):
    m = re.match(r"^([LR])(\d+)$", t)
    if m:
        side = {"L": "left", "R": "right"}[m.group(1)]
        d = m.group(2)
        if len(d) == 1:
            return f"{side} thalamic DBS lead, contact {d} (channel name as recorded)"
        return f"{side} thalamic DBS lead, bipolar contacts {d[0]}-{d[1:]} (channel name as recorded)"
    if t == "CREF":
        return "amplifier common reference channel (TMSi Saga)"
    if t in EEG:
        return "scalp EEG, 10-20 position %s" % t
    if t in EMG:
        return "EMG (forearm/hand muscle; channel name as recorded)"
    mm = re.match(r"^Ac([lr])([xyz])$", t)
    if mm:
        return "tri-axial accelerometer on the back of the %s hand, axis %s" % ({"l": "left", "r": "right"}[mm.group(1)], mm.group(2))
    if t in ("FrcL", "FrcR"):
        return "recorded channel %s (name as recorded; not described in the release)" % t
    if t == "NAN":
        return "unused amplifier input (all zeros), named 'NAN' in the recording"
    return "online processing / stimulation-control channel of the recording set-up, named '%s' (not described in the release)" % t


mats = sorted(glob.glob(os.path.join(X, "*", "Posture_*.mat")))
if len(mats) != 24 or len({os.path.dirname(f) for f in mats}) != 12:
    raise ValueError("Expected two posture recordings per participant in the Oxford release")
rep = {"recordings": []}
subs = []
for f in mats:
    folder = os.path.basename(os.path.dirname(f))
    cond = {"posture_off.mat": "off", "posture_on.mat": "on"}[os.path.basename(f).lower()]
    sub = "sub-" + folder
    stem = f"{sub}_task-posture_acq-dbs{cond}"
    D = os.path.join(OUT, sub, "ieeg")
    os.makedirs(D, exist_ok=True)
    with h5py.File(f, "r") as h:
        g = h["SmrData"]
        sr = float(g["SR"][()].ravel()[0])
        tits = [h5s(h, r) for r in g["WvTits"][()].ravel()]
        x = g["WvData"][()]
        md = g["markerData"][()].ravel().astype(int); mt = g["markerTime"][()].ravel().astype(float)
    if x.shape[1] != len(tits):
        x = x.T
    n, nch = x.shape
    smr = f[:-4] + ".smr"
    son = son_channels(smr) if os.path.exists(smr) else []
    son_by_title = {}
    for c in son:
        son_by_title.setdefault(c["title"], []).append(c)
    # unique BIDS names (duplicates in the recording get _2, _3)
    names, seen = [], {}
    for t in tits:
        seen[t] = seen.get(t, 0) + 1
        names.append(t if seen[t] == 1 else f"{t}_{seen[t]}")
    units = []
    used = {}
    for t in tits:
        k = used.get(t, 0); used[t] = k + 1
        cands = son_by_title.get(t, [])
        u = UNITS.get(cands[k]["units"].strip(), "n/a") if k < len(cands) else "n/a"
        units.append(u)
    X32 = np.ascontiguousarray(x.astype("<f4"))
    X32.tofile(os.path.join(D, stem + "_ieeg.eeg"))
    write_vhdr(os.path.join(D, stem + "_ieeg"), nch, sr, names, units,
               comment="Spike2 MATLAB export converted to float32")
    back = np.fromfile(os.path.join(D, stem + "_ieeg.eeg"), dtype="<f4").reshape(-1, nch)
    rel = [float(np.max(np.abs(back[:, i] - x[:, i])) / (np.max(np.abs(x[:, i])) or 1.0)) for i in range(nch)]
    raw = mne.io.read_raw_brainvision(os.path.join(D, stem + "_ieeg.vhdr"), preload=False)
    mne_ok = raw.n_times == n and len(raw.ch_names) == nch
    rt = back.shape == x.shape and max(rel) < 1e-6 and mne_ok
    if not rt:
        raise ValueError("BrainVision round-trip failed")
    # events: every marker as recorded, plus posture-hold blocks (marker 2 followed by 3)
    lab = {2: "posture_start", 3: "posture_end"}
    rows = [[round(t, 6), 0, lab.get(v, "marker_%d" % v), int(v), int(round(t * sr))] for v, t in zip(md, mt)]
    for i in range(len(md) - 1):
        if md[i] == 2 and md[i + 1] == 3:
            rows.append([round(mt[i], 6), round(mt[i + 1] - mt[i], 6), "posture_hold", "n/a", int(round(mt[i] * sr))])
    rows.sort(key=lambda r: (r[0], r[2]))
    wtsv(os.path.join(D, stem + "_events.tsv"), ["onset", "duration", "trial_type", "value", "sample"], rows)
    lfp = [nm for nm, t in zip(names, tits) if ctype(t) == "DBS"]
    if sr not in (2048, 4096):
        raise ValueError("Unrecognized recording rate")
    saga = sr == 4096
    ref_lfp = "amplifier common reference (TMSi Saga, monopolar recording)" if saga else "n/a"
    crow = []
    for nm, t, u in zip(names, tits, units):
        ty = ctype(t)
        if ty == "DBS" and re.match(r"^[LR]\d\d+$", t):
            ref = "bipolar"
        elif ty == "DBS":
            ref = ref_lfp
        else:
            ref = "n/a"
        st = "bad" if np.all(x[:, names.index(nm)] == 0) else "good"
        crow.append([nm, ty, u, "n/a", "n/a", sr, ref, ("left" if t.startswith("L") else "right") if ty == "DBS" else "n/a", st,
                     "flat (all values 0) in the release" if st == "bad" else "n/a", cdesc(t, sr)])
    wtsv(os.path.join(D, stem + "_channels.tsv"),
         ["name", "type", "units", "low_cutoff", "high_cutoff", "sampling_frequency", "reference", "group", "status", "status_description", "description"], crow)
    counts = {k: sum(1 for r in crow if r[1] == k) for k in ("DBS", "EEG", "EMG", "MISC", "REF")}
    wjson(os.path.join(D, stem + "_ieeg.json"), {
        "TaskName": "posture",
        "TaskDescription": 'Seated posture holding with arms raised and elbows flexed, alternating with rest. DBS %s.' % cond.upper(),
        "SamplingFrequency": sr, "PowerLineFrequency": 50,
        "SoftwareFilters": "n/a", "HardwareFilters": "n/a",
        "Manufacturer": "TMS International", "ManufacturersModelName": "Saga" if saga else "Porti",
        "iEEGReference": ("monopolar contacts against the amplifier common reference (TMSi Saga; He et al. 2025)" if saga else
                          'TMSi Porti differential bipolar recording for paired contacts. The reference for any single-contact channel is unspecified.'),
        "iEEGGround": "n/a",
        "iEEGPlacementScheme": "bilateral DBS leads targeting VIM thalamus and/or PSA/ZI (He et al. 2025)",
        "RecordingType": "continuous", "RecordingDuration": round(n / sr, 6),
        "DBSChannelCount": counts["DBS"], "EEGChannelCount": counts["EEG"], "EMGChannelCount": counts["EMG"], "MiscChannelCount": counts["MISC"],
        "ECOGChannelCount": 0, "SEEGChannelCount": 0,
        "ElectricalStimulation": cond == "on",
        **({"ElectricalStimulationParameters": 'Continuous DBS at 130 Hz with a 60 microsecond pulse width and 20 microsecond interphase gap (study protocol, He et al. 2025).'} if cond == "on" else {}),
    })
    rep["recordings"].append(dict(stem=stem, sfreq=sr, n_ch=nch, n_samples=int(n), dur_s=n / sr,
                                  n_markers=int(len(md)), max_rel_err=max(rel), mne_read_ok=bool(mne_ok), roundtrip_ok=bool(rt),
                                  units=dict(zip(names, units)), son_channels=len(son)))
    if sub not in subs:
        subs.append(sub)
    print(stem, sr, nch, n, "%.1fs" % (n / sr), "markers", len(md), "rt", rt, "units", sorted(set(units)), flush=True)

for sub in subs:
    D = os.path.join(OUT, sub, "ieeg")
    lf = sorted({c for r in rep["recordings"] if r["stem"].startswith(sub + "_") for c, u in r["units"].items() if ctype(c) == "DBS"})
    wtsv(os.path.join(D, f"{sub}_space-Other_electrodes.tsv"), ["name", "x", "y", "z", "size", "group", "hemisphere", "region_stated"],
         [[c, "n/a", "n/a", "n/a", "n/a", c[0], c[0], "VIM thalamus and/or PSA/ZI (DBS target, He et al. 2025); contact not localised in the release"] for c in lf])
    wjson(os.path.join(D, f"{sub}_space-Other_electrodes.json"), {"SpatialReference": "none: no electrode coordinates are included in the source release (x, y, z = n/a)", "hemisphere": {"Description": "from the channel name (L/R)"},
                                                                  "region_stated": {"Description": "DBS target stated in He et al. 2025 Table 1 (VIM-PSA for St George's patients, VIM for Oxford/Cologne)"}})
    wjson(os.path.join(D, f"{sub}_space-Other_coordsystem.json"), {"iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "n/a",
                                                                   "iEEGCoordinateSystemDescription": "No contact coordinates are released (the authors' Lead-DBS reconstructions are not shared). Electrodes listed with x, y, z = n/a."})
prow = []
for s in subs:
    sr = {r["sfreq"] for r in rep["recordings"] if r["stem"].startswith(s + "_")}.pop()
    prow.append([s, "essential tremor", "TMSi Saga" if sr == 4096 else "TMSi Porti"])
wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "diagnosis", "amplifier"], prow)
wjson(os.path.join(OUT, "task-posture_events.json"), {
    "trial_type": {"Description": "Spike2 'Marker' channel codes as recorded, and derived blocks",
                   "Levels": {"posture_start": "marker 2: start of a posture-holding block (release README)", "posture_end": "marker 3: end of a posture-holding block (release README)",
                              "marker_0": "marker 0 (not described in the release)", "marker_1": "marker 1 (not described in the release)",
                              "posture_hold": "derived: from a marker 2 to the next marker 3 (duration = block length)"}},
    "value": {"Description": "marker code as recorded (n/a for derived posture_hold rows)"},
    "sample": {"Description": "onset x sampling frequency, rounded (0-based)"}})

# Use the curated study metadata distributed with this converter.

root = Path(__file__).resolve().parents[1]
for name in ("participants.json", "dataset_description.json", "README.md", "CHANGES", "LICENSE", ".gitattributes"):
    shutil.copyfile(root / name, Path(OUT) / name)
os.makedirs(os.path.join(OUT, "code"), exist_ok=True)
for name in ("b3w12_convert_etb.py", "b3w3_common.py", "fix_channel_units.py"):
    shutil.copyfile(root / "code" / name, Path(OUT) / "code" / name)
wjson(os.path.join(OUT, "code", "conversion_report.json"), rep)
