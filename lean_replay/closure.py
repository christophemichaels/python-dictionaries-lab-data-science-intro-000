"""Import closure of a Lean module inside a blobless sparse clone; adds needed files to the sparse checkout in batches.
Usage: python3 -I closure.py <repo_dir> <root_module> <out_list>"""
import os, re, subprocess, sys
repo, root, out = sys.argv[1], sys.argv[2], sys.argv[3]
IMP = re.compile(r'^\s*(?:(?:public|private|meta)\s+)*import\s+(?:all\s+)?([A-Za-z_«][\w.«»\']*)', re.M)
def path(mod): return os.path.join('lean', *mod.split('.')) + '.lean'
def git(*a): return subprocess.run(['git', '-C', repo] + list(a), capture_output=True, text=True)
git('sparse-checkout', 'set', '--no-cone', '/lean/lean-toolchain', '/lean/lakefile.lean', '/lean/ComparatorChallenges/')
seen, frontier, external = set(), {root}, set()
level = 0
while frontier:
    level += 1
    batch = sorted(m for m in frontier if m not in seen)
    seen |= set(batch)
    r = git('sparse-checkout', 'add', *['/' + path(m) for m in batch])
    if r.returncode: print("sparse add failed:", r.stderr[:300]); sys.exit(1)
    nxt = set()
    for m in batch:
        f = os.path.join(repo, path(m))
        if not os.path.exists(f): print("MISSING", m); continue
        head = open(f, encoding='utf-8', errors='replace').read()
        for im in IMP.findall(head):
            if im.startswith('OAI.') or im == 'OAI':
                if im not in seen: nxt.add(im)
            else:
                external.add(im.split('.')[0])
    print(f"level {level}: {len(batch)} modules, next {len(nxt)}", flush=True)
    frontier = nxt
open(out, 'w').write("\n".join(sorted(seen)) + "\n")
print("TOTAL OAI modules:", len(seen)); print("external roots:", sorted(external))
