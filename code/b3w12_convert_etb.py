"""d3-mrc-et-bilateral (MRC BNDU Cambium doi:10.60964/bndu-kshc-a492, CC BY-SA 4.0) -> raw BIDS-iEEG dataset.

Release (measured, Jobs ieeg-b3w12-insp-et-bilateral-1008070428, ieeg-b3w12-etb-probe-1008071406): folders 0001-0015; 12 have the
raw posture-task recordings Posture_off.mat / Posture_on.mat (MATLAB v7.3; SmrData.FileName, SR, WvTits, WvData, markerData,
markerTime; written from the Spike2 .smr by the authors' SMR_File_To_Mat.m, which only scales int16 by the channel scale/offset)
and the same recordings as Spike2 .smr. Folders 0002, 0008, 0010 only have ftData_*.mat (2-s epochs, processed): not converted.
Recordings: TMSi Porti at 2048 Hz (8 folders) or TMSi Saga at 4096 Hz (4 folders); thalamic LFP (monopolar contacts and/or bipolar
pairs, names as recorded), scalp EEG, EMG, tri-axial accelerometers, force and online stimulation-control channels.
Values are written unchanged as float32 BrainVision (round-trip checked per channel); units from the Spike2 channel headers.
Privacy: the .mat FileName fields contain original file paths with dates, hospital study codes and initials; the .smr headers
contain recording dates. sourcedata/ gets copies with FileName replaced by the plain file name, MAT 'Created on' day -> 01, Spike2
header date day -> 01 and the 'Data and Time Of Rec.' comment date masked; a full-file scan of every copied .smr must show no
date-like or code-like string (gate).
Usage: python b3w12_convert_etb.py <work_dir> <bids_root>
"""
import glob
import json
import os
import re
import shutil
import struct
import sys

import h5py
import mne
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from b3w3_common import scrub_mat_header, wjson, write_vhdr, wtsv  # noqa: E402

mne.set_log_level("ERROR")
W, OUT = sys.argv[1], sys.argv[2]
X = glob.glob(os.path.join(W, "extracted", "Cortico-thalmo-tremor", "BNDU*"))[0]
# Same recordings as d3-mrc-et-tasks (identical sample counts of the posture files + zero-lag correlation of the 1 Hz high-passed LFP,
# probe Job ieeg-b3w12-etb-probe-1008071406). ETk = patient k of He et al. 2021 Table 1 = patient 1-7/12 of He et al. 2025 Table 1.
MATCH = {"0003": ("ET2", "off+on"), "0005": ("ET3", "off+on"), "0004": ("ET4", "off only (the on files differ)"), "0015": ("ET5", "off+on"),
         "0014": ("ET6", "off+on"), "0012": ("ET7", "off+on"), "0006": ("ET8", "off+on")}
T1 = {"ET2": ("M", 61), "ET3": ("M", 75), "ET4": ("M", 70), "ET5": ("F", 62), "ET6": ("M", 70), "ET7": ("M", 67), "ET8": ("F", 65)}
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
        return "ACCEL"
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
rep = {"recordings": [], "smr_scan": {}}
subs = []
for f in mats:
    folder = os.path.basename(os.path.dirname(f))
    cond = "off" if "off" in os.path.basename(f).lower() else "on"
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
               comment="b3w12_convert_etb.py: release %s/%s SmrData.WvData values unchanged as float32" % (folder, os.path.basename(f)))
    back = np.fromfile(os.path.join(D, stem + "_ieeg.eeg"), dtype="<f4").reshape(-1, nch)
    rel = [float(np.max(np.abs(back[:, i] - x[:, i])) / (np.max(np.abs(x[:, i])) or 1.0)) for i in range(nch)]
    raw = mne.io.read_raw_brainvision(os.path.join(D, stem + "_ieeg.vhdr"), preload=False)
    mne_ok = raw.n_times == n and len(raw.ch_names) == nch
    rt = back.shape == x.shape and max(rel) < 1e-6 and mne_ok
    # events: every marker as recorded, plus posture-hold blocks (marker 2 followed by 3)
    lab = {2: "posture_start", 3: "posture_end"}
    rows = [[round(t, 6), 0, lab.get(v, "marker_%d" % v), int(v), int(round(t * sr))] for v, t in zip(md, mt)]
    for i in range(len(md) - 1):
        if md[i] == 2 and md[i + 1] == 3:
            rows.append([round(mt[i], 6), round(mt[i + 1] - mt[i], 6), "posture_hold", "n/a", int(round(mt[i] * sr))])
    rows.sort(key=lambda r: (r[0], r[2]))
    wtsv(os.path.join(D, stem + "_events.tsv"), ["onset", "duration", "trial_type", "value", "sample"], rows)
    lfp = [nm for nm, t in zip(names, tits) if ctype(t) == "DBS"]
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
    counts = {k: sum(1 for r in crow if r[1] == k) for k in ("DBS", "EEG", "EMG", "ACCEL", "MISC", "REF")}
    wjson(os.path.join(D, stem + "_ieeg.json"), {
        "TaskName": "posture",
        "TaskDescription": "Tremor-provoking posture (both arms raised to shoulder level, elbows flexed, fingers pointing to the centre, sitting) held for ~20-30 s per block, alternating with rest, 6-10 blocks; DBS %s (release README; He et al. 2025)" % cond.upper(),
        "SamplingFrequency": sr, "PowerLineFrequency": 50,
        "SoftwareFilters": "n/a", "HardwareFilters": "n/a",
        "Manufacturer": "TMS International", "ManufacturersModelName": "Saga" if saga else "Porti",
        "iEEGReference": ("monopolar contacts against the amplifier common reference (TMSi Saga; He et al. 2025)" if saga else
                          "TMSi Porti: thalamic LFPs recorded in differential bipolar mode (channels named with two contact digits, e.g. L02); single-digit channels are single contacts against the amplifier reference (He et al. 2025)"),
        "iEEGGround": "n/a",
        "iEEGPlacementScheme": "bilateral DBS leads targeting VIM thalamus and/or PSA/ZI (He et al. 2025)",
        "RecordingType": "continuous", "RecordingDuration": round(n / sr, 6),
        "DBSChannelCount": counts["DBS"], "EEGChannelCount": counts["EEG"], "EMGChannelCount": counts["EMG"], "MiscChannelCount": counts["MISC"] + counts["ACCEL"] + counts["REF"],
        "ECOGChannelCount": 0, "SEEGChannelCount": 0,
        "ElectricalStimulation": cond == "on",
        "ElectricalStimulationParameters": "DBS-%s. He et al. 2025: continuous monopolar stimulation, 130 Hz, 60 us pulse width, 20 us interphase gap; bilateral except patients 1, 2 and 14 (unilateral)" % cond.upper(),
    })
    rep["recordings"].append(dict(src=f"{folder}/{os.path.basename(f)}", stem=stem, sfreq=sr, n_ch=nch, n_samples=int(n), dur_s=n / sr,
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
    fo = s[4:]
    sr = {r["sfreq"] for r in rep["recordings"] if r["stem"].startswith(s + "_")}.pop()
    m = MATCH.get(fo)
    sx, ag = T1[m[0]] if m else ("n/a", "n/a")
    prow.append([s, "essential tremor", "TMSi Saga" if sr == 4096 else "TMSi Porti", sx, ag, m[0] if m else "n/a", m[1] if m else "n/a"])
wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "diagnosis", "amplifier", "sex", "age", "et_tasks_participant", "et_tasks_shared_recordings"], prow)
wjson(os.path.join(OUT, "participants.json"), {
    "participant_id": {"Description": "sub-<folder> = release folder 0001-0015 (the release says this numbering does not match the subject ids of its processed tables; it is not the patient numbering of He et al. 2025)"},
    "diagnosis": {"Description": "essential tremor (release; He et al. 2025)"},
    "amplifier": {"Description": "TMSi Porti (2048 Hz) or TMSi Saga (4096 Hz), from the recording header / sampling rate"},
    "sex": {"Description": "Only where the participant is identified by data: He et al. 2021 Table 1 for the matched et_tasks_participant", "Levels": {"F": "female", "M": "male"}},
    "age": {"Description": "Only where the participant is identified by data: age (years) in He et al. 2021 Table 1 for the matched et_tasks_participant", "Units": "year"},
    "et_tasks_participant": {"Description": "Participant of the MRC BNDU dataset doi:10.5287/bodleian:ZVNyvrw7R (Rodriguez, He, Tan 2022; NEMAR derivative of it) whose posture recordings are identical to this participant's (same sample count, zero-lag correlation of the 1 Hz high-passed LFP up to 0.998)"},
    "et_tasks_shared_recordings": {"Description": "which posture recordings are shared with that dataset"}})
wjson(os.path.join(OUT, "task-posture_events.json"), {
    "trial_type": {"Description": "Spike2 'Marker' channel codes as recorded, and derived blocks",
                   "Levels": {"posture_start": "marker 2: start of a posture-holding block (release README)", "posture_end": "marker 3: end of a posture-holding block (release README)",
                              "marker_0": "marker 0 (not described in the release)", "marker_1": "marker 1 (not described in the release)",
                              "posture_hold": "derived: from a marker 2 to the next marker 3 (duration = block length)"}},
    "value": {"Description": "marker code as recorded (n/a for derived posture_hold rows)"},
    "sample": {"Description": "onset x sampling frequency, rounded (0-based)"}})

# ---- sourcedata: scrubbed copies of the raw originals ----
SD = os.path.join(OUT, "sourcedata", "bndu-cortico-thalamo-tremor")
DATE = re.compile(rb"(\d{1,2})/(\d{1,2})/((?:19|20)\d\d)")
CODES = re.compile(rb"(SG0\d\d|OxMS|StGeorge|BiStim_Phasic|aDBS_Tremor|J:\\\\)")
for f in mats:
    folder = os.path.basename(os.path.dirname(f)); d = os.path.join(SD, folder); os.makedirs(d, exist_ok=True)
    o = os.path.join(d, os.path.basename(f)); shutil.copy2(f, o)
    with open(o, "r+b") as fh:
        hdr = fh.read(128); new, _ch = scrub_mat_header(hdr); assert len(new) == len(hdr); fh.seek(0); fh.write(new)
    with h5py.File(o, "r+") as h:
        ds = h["SmrData/FileName"]; L = ds.shape[0]
        plain = (os.path.splitext(os.path.basename(f))[0] + ".smr").ljust(L)[:L]
        ds[...] = np.array([ord(c) for c in plain], dtype=ds.dtype).reshape(ds.shape)
    smr = f[:-4] + ".smr"
    if os.path.exists(smr):
        so = os.path.join(d, os.path.basename(smr)); shutil.copy2(smr, so)
        with open(so, "r+b") as fh:
            fh.seek(56); fh.write(b"\x01")  # SON header timeDate.ucDay -> 01 (year, month kept)
            fh.seek(0); head = bytearray(fh.read(512))
            for m in DATE.finditer(bytes(head)):
                a, b_ = m.span(1)[0], m.span(2)[1]
                head[a:b_] = re.sub(rb"\d", b"0", bytes(head[a:b_]))  # mask day and month (format d/m vs m/d is not consistent)
            fh.seek(0); fh.write(bytes(head))
        data = open(so, "rb").read()
        strs = set(s.decode("latin1") for s in re.findall(rb"[\x20-\x7e]{6,}", data))
        rep["smr_scan"][f"{folder}/{os.path.basename(smr)}"] = dict(
            dates=[m.group(0).decode() for m in DATE.finditer(data) if (m.group(1) + m.group(2)).strip(b"0")][:10],  # our own masking leaves 0/0/yyyy
            codes=[m.group(0).decode("latin1") for m in CODES.finditer(data)][:10],
            n_strings=len(strs), sample_strings=sorted(strs)[:60])
    with h5py.File(o, "r") as h:
        fn = "".join(chr(c) for c in h["SmrData/FileName"][()].ravel())
    assert not CODES.search(fn.encode()) and "\\" not in fn, fn
    assert b"Created on" not in open(o, "rb").read(128) or re.search(rb"Created on: [A-Z][a-z]{2} +01 ", open(o, "rb").read(128)), open(o, "rb").read(128)
for f in sorted(glob.glob(os.path.join(X, "*", "deltaT2.txt")) + glob.glob(os.path.join(X, "*", "fileName_*.txt")) + [os.path.join(X, "README.txt")]):
    d = os.path.join(SD, os.path.relpath(os.path.dirname(f), X)); os.makedirs(d, exist_ok=True)
    shutil.copy2(f, os.path.join(d, os.path.basename(f)))
bad_smr = {k: v for k, v in rep["smr_scan"].items() if v["dates"] or v["codes"]}
rep["smr_scan_bad"] = bad_smr
os.makedirs(os.path.join(OUT, "code"), exist_ok=True)
for fn in (os.path.abspath(__file__), os.path.join(os.path.dirname(os.path.abspath(__file__)), "b3w3_common.py")):
    shutil.copy(fn, os.path.join(OUT, "code", os.path.basename(fn)))
json.dump({k: v for k, v in rep.items() if k != "smr_scan"} | {"smr_scan": {k: {kk: vv for kk, vv in v.items() if kk != "sample_strings"} for k, v in rep["smr_scan"].items()}},
          open(os.path.join(OUT, "code", "conversion_report.json"), "w"), indent=1)
json.dump(rep, open(os.path.join(W, "CONVERT_REPORT_FULL.json"), "w"), indent=1)  # outside the BIDS tree (has header strings for review)
hrs = sum(r["dur_s"] for r in rep["recordings"]) / 3600
DOI = "10.60964/bndu-kshc-a492"
wjson(os.path.join(OUT, "dataset_description.json"), {
    "Name": "Bilateral thalamic LFP, EEG, EMG and hand tremor in essential tremor during posture holding, DBS off and on (He, Tan; MRC BNDU; raw)",
    "BIDSVersion": "1.10.0", "DatasetType": "raw", "License": "CC-BY-SA-4.0",
    "Authors": ["Shenghong He", "Huiling Tan"],
    "HowToAcknowledge": "Cite the dataset (He S, Tan H. Bilateral recordings of EEGs, LFPs, and tremor in people with essential tremor under DBS-OFF and DBS-ON conditions. University of Oxford, 2025. doi:10.60964/bndu-kshc-a492) and He S et al. Cortico-thalamic tremor circuits and their associations with deep brain stimulation effects in essential tremor. Brain 2025;148(6):2093-2107.",
    "Funding": ["Medical Research Council (MC_UU_00003/2)", "Medical Research Council (MR/R020418/1)", "Medical Research Council (MR/X023141/1)",
                "National Institute for Health Research Oxford Biomedical Research Centre", "Guarantors of Brain"],
    "ReferencesAndLinks": ["https://doi.org/" + DOI, "https://data.mrc.ox.ac.uk/data-set/bilateral-recordings-eegs-lfps-and-tremor-people-essential-tremor-under-dbs-and-dbs",
                           "https://doi.org/10.1093/brain/awae387", "https://doi.org/10.1002/mds.28513"],
    "Keywords": ["essential tremor", "deep brain stimulation", "thalamus", "VIM", "local field potential", "EEG", "tremor", "accelerometer", "cortico-thalamic"],
    "GeneratedBy": [{"Name": "b3w12_convert_etb.py", "Description": "Repackaging of the authors' raw .mat exports of the Spike2 recordings to BrainVision float32 with unchanged values; markers to events.tsv. Code in code/."}],
    "SourceDatasets": [{"DOI": "doi:" + DOI, "URL": "https://data.mrc.ox.ac.uk/data-set/bilateral-recordings-eegs-lfps-and-tremor-people-essential-tremor-under-dbs-and-dbs",
                        "Version": "2025 (Cortico-thalmo-tremor.zip, sha256 in the W12 ledger)"}],
})
sub_list = ", ".join(s[4:] for s in subs)
open(os.path.join(OUT, "README"), "w").write(f"""# Bilateral thalamic LFP, EEG and tremor in essential tremor, DBS off and on (MRC BNDU) - raw

Simultaneous thalamic local field potentials (LFPs) from bilateral DBS leads (targeting the ventral intermediate thalamus
(VIM) and/or the posterior subthalamic area / zona incerta), scalp EEG, EMG and tri-axial hand accelerometry from people with
essential tremor, recorded while the DBS leads were externalised 1-6 days after implantation. Participants held a
tremor-provoking posture (both arms raised to shoulder level with flexed elbows, fingers of both hands pointing to the centre,
sitting) in blocks of about 20-30 s alternating with rest, once with DBS off and once with continuous DBS on.

## Source
- Dataset: He S, Tan H. "Bilateral recordings of EEGs, LFPs, and tremor in people with essential tremor under DBS-OFF and
  DBS-ON conditions". University of Oxford (MRC Brain Network Dynamics Unit), 2025. doi:{DOI}.
  Licence: Creative Commons Attribution-ShareAlike 4.0 International (CC BY-SA 4.0), as stated on the record page, on the
  download form and in the README inside the zip ("CC BY-SA 4"). This repackaging is distributed under the same licence.
- First published in: He S, West TO, Plazas FR, Wehmeyer L, Pogosyan A, Deli A, Wiest C, Herz DM, Simpson TG, Andrade P,
  Baig F, Hart MG, Morgante F, FitzGerald JJ, Barbe MT, Visser-Vandewalle V, Green AL, Pereira EA, Cagnan H, Tan H.
  Cortico-thalamic tremor circuits and their associations with deep brain stimulation effects in essential tremor.
  Brain. 2025;148(6):2093-2107. doi:10.1093/brain/awae387 (PMC12129747).
- Funding: Medical Research Council (MC_UU_00003/2, MR/R020418/1, MR/X023141/1); National Institute for Health Research
  Oxford Biomedical Research Centre; Guarantors of Brain.

## Contents
- {len(subs)} participants (`sub-<folder>` = release folders {sub_list}), {len(rep['recordings'])} continuous recordings,
  {hrs:.2f} h in total (about 3-12 min each). The paper recorded 15 participants; the release shares raw data for 12. For
  folders 0002, 0008 and 0010 it only has 2-s epochs (`ftData_*.mat`, processed), which are not included here.
- `task-posture_acq-dbs<off|on>`: release files `Posture_off.mat` / `Posture_on.mat`.
- Channels: every recorded channel of the release `.mat` files, names as recorded, values unchanged (float32), units from
  the Spike2 channel headers (`n/a` where the header has none). Types: `DBS` = thalamic LFP (names `L<k>`/`R<k>` = single
  contact k of the left/right lead; `L<j><k>` = bipolar pair j-k), `EEG`, `EMG`, `ACCEL` (`Acl*`/`Acr*` = left/right hand
  accelerometer x/y/z), `REF` (`CREF`, TMSi Saga common reference), `MISC` (force channels FrcL/FrcR and the online
  processing / stimulation-control channels of the recording set-up such as F_*, S_*, Amp*, Am*, Rs*, which the release does
  not describe). Duplicate channel names in a recording get a suffix `_2`. All-zero channels are marked `bad`.
- Amplifiers: TMSi Porti at 2048 Hz (bipolar LFP recording) or TMSi Saga at 4096 Hz (monopolar LFP against the common
  reference), as in He et al. 2025.
- `events.tsv`: the Spike2 `Marker` channel as recorded (2 = start, 3 = end of a posture-holding block per the release
  README; codes 0 and 1 are also present and not described) and derived `posture_hold` blocks.
- `sourcedata/bndu-cortico-thalamo-tremor/<folder>/`: the release's raw originals, `Posture_<off|on>.smr` (Spike2) and
  `Posture_<off|on>.mat`, plus `deltaT2.txt` (channels and tremor frequency the authors used per participant),
  `fileName_*.txt` and the release README. They are privacy-scrubbed copies (see below); the signal data are unchanged.
- Not included (available from the source): processed tables and epochs (`ftData_*.mat`, `Code/tableIndividualChannel.mat`)
  and the MATLAB code.

## Localisation
The release has no contact coordinates or anatomical labels. `electrodes.tsv` lists the LFP channels per participant with
x, y, z = n/a, the hemisphere from the channel name and the stated DBS target (He et al. 2025 Table 1: VIM-PSA at St George's,
VIM at Oxford and Cologne; leads Abbott Infinity, Boston Scientific and Medtronic SenSight).

## Participants
The release folder numbering is not the patient numbering of He et al. 2025, so clinical details cannot be attached by
number. He et al. 2025 state that their patients 1-7 and 12 were published in He et al. 2021 (Mov Disord 36(4):863), whose
data are the MRC BNDU dataset doi:10.5287/bodleian:ZVNyvrw7R (participants ET1-ET8). Seven folders contain posture
recordings that are identical to posture recordings of that dataset (same number of samples, zero-lag correlation of the
1 Hz high-passed LFP up to 0.998): 0003 = ET2, 0005 = ET3, 0004 = ET4 (off recording only), 0015 = ET5, 0014 = ET6,
0012 = ET7, 0006 = ET8. For these, `participants.tsv` gives sex and age from He et al. 2021 Table 1. The other folders have
`n/a`. Group level (He et al. 2025): 15 patients, mean age 69.1 +/- 7.3 years, six female.

## Overlap with other datasets
The MRC BNDU dataset doi:10.5287/bodleian:ZVNyvrw7R (separate NEMAR derivative dataset) contains the 1 Hz high-passed LFP
(LFP only) of 13 of the posture recordings included here, plus pegboard and pouring recordings that are not in this dataset.

## Privacy
The `.mat` files stored the original file path in `SmrData.FileName` (folder names with hospital study codes, file names with
dates and initials); in the copies under sourcedata it is replaced by the plain file name (`Posture_off.smr`, padded). The MAT
header creation date and the Spike2 header recording date have the day set to 01; the Spike2 file comment "Data and Time Of
Rec." has day and month masked (`00/00/<year>`). No names were found. BIDS files carry no dates.
""")
open(os.path.join(OUT, "CHANGES"), "w").write("1.0.0 2026-10-08\n  - Repackaging of doi:10.60964/bndu-kshc-a492 (raw recordings) for NEMAR.\n")
open(os.path.join(OUT, ".bidsignore"), "w").write("code/\n")
rt_all = all(r["roundtrip_ok"] for r in rep["recordings"]) and not bad_smr
print("SMR_SCAN_BAD", json.dumps(bad_smr)[:2000])
print(json.dumps({"recordings": len(rep["recordings"]), "subjects": subs, "hours": hrs, "rt_all": rt_all}))
print("CONVERT_DONE")
