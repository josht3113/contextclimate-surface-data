"""Run CNECT's own scripts (C03 detection/tracking, C03 system detection, C04 subset,
C17 export) over ROOT for months START..END (inclusive, YYYY-MM), editing only their
path/date/resolution assignments. CNECT_DIR = 'Version 13_3 Scripts' of the cloned repo.
If the last month is partial (LAST iso time), still-active tracks are exported too."""
import os, re, sys, subprocess, datetime as dt

CN, ROOT, START, END = sys.argv[1:5]
CN = os.path.abspath(CN); ROOT = os.path.abspath(ROOT)
LAST = sys.argv[5] if len(sys.argv) > 5 else None
VER = "13_3E5R"

def ym(s): y, m = map(int, s.split("-")); return y, m
def nxt(y, m): return (y + (m == 12), m % 12 + 1)
y0, m0 = ym(START); y1, m1 = ym(END)
end_excl = nxt(y1, m1)
if LAST:
    L = dt.datetime.fromisoformat(LAST) + dt.timedelta(hours=3)
    endtime = [L.year, L.month, L.day, L.hour, 0, 0]
else:
    endtime = [end_excl[0], end_excl[1], 1, 0, 0, 0]
start = [y0, m0, 1, 0, 0, 0]

def run(script, subs, append=""):
    src = open(os.path.join(CN, script)).read()
    for k, v in subs.items():
        src, n = re.subn(rf"^{k}\s*=.*$", f"{k} = {v}", src, count=1, flags=re.M)
        assert n == 1, (script, k)
    out = os.path.join(CN, "_run_" + script)
    open(out, "w").write(src + append)
    print("==>", script, flush=True)
    subprocess.run([sys.executable, out], check=True, cwd=CN)

partial = "" if not LAST else f'''
# --- added: export still-active tracks for the partial final month ---
Y, M = str(t[0]), md.dd[t[1]-1]
if not (t[2] == 1 and t[3] == 0):
    ct, ct_inactive = md.splitActiveTracks(ct, cf1)
    pd.to_pickle(ct_inactive + ct, trkpath+"/CycloneTracks/"+Y+"/cyclonetracks"+Y+M+".pkl")
    pd.to_pickle(ct, trkpath+"/ActiveTracks/"+Y+"/activetracks"+Y+M+".pkl")
    print("partial month exported", Y, M, len(ct_inactive), len(ct))
'''
run("C03_CycloneDetection_13_3.py", dict(path=repr(ROOT), verd='"13_3"', vert='"E5R"', spres="25", prior="0",
    starttime=str(start), endtime=str(endtime), timestep="[0,0,0,3,0,0]"), partial)
trk = f"{ROOT}/CycloneTracking/tracking{VER}"
sys_end = [end_excl[0], end_excl[1], 1, 0, 0, 0]
run("C03_SystemDetection_13.py", dict(inpath=repr(trk + "/"), starttime=str(start), endtime=str(sys_end), reftime=str(start)))
run("C04_Subset_Crossing_byGridMask_andLength_13.py", dict(path=repr(ROOT), inpath=repr(trk), starttime=str(start), endtime=str(sys_end)))
for y in range(y0, y1 + 1):
    ma = m0 if y == y0 else 1; mb = m1 if y == y1 else 12
    run("C17_ExportToCSV_V14.py", dict(vers=repr(VER), bbox='"BBox10"', path=repr(trk), years=f"range({y},{y+1})", mos=f"range({ma},{mb+1})"))
print("done")
