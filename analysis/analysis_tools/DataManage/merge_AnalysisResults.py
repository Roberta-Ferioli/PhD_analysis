import glob
import ROOT

ROOT.TH1.AddDirectory(False)

files = sorted(glob.glob("hy_*/AnalysisResults.root"))
print(f"Trovati {len(files)} file")

summed = {}      # percorso completo -> oggetto sommato
skipped = set()  # classi non gestite


def walk(directory, path=""):
    for key in directory.GetListOfKeys():
        name = key.GetName()
        full = f"{path}/{name}" if path else name
        obj = key.ReadObj()

        if obj.InheritsFrom("TDirectory"):
            walk(obj, full)
        elif obj.InheritsFrom("TH1") or obj.InheritsFrom("THnBase"):
            if full in summed:
                summed[full].Add(obj)
            else:
                h = obj.Clone()
                if h.InheritsFrom("TH1"):
                    h.SetDirectory(0)
                summed[full] = h
        else:
            if full not in skipped:
                print(f"Salto {full} ({obj.ClassName()})")
                skipped.add(full)


for fname in files:
    print(f"Leggo {fname}")
    f = ROOT.TFile.Open(fname)
    if not f or f.IsZombie():
        print(f"  ATTENZIONE: impossibile aprire {fname}")
        continue
    walk(f)
    f.Close()


def get_or_make_dir(root_file, dir_path):
    d = root_file
    for part in dir_path.split("/"):
        if not part:
            continue
        sub = d.Get(part)
        if not sub:
            sub = d.mkdir(part)
        d = sub
    return d


out = ROOT.TFile("AnalysisResults_merged.root", "RECREATE")
for full, h in summed.items():
    dir_path, _, hname = full.rpartition("/")
    d = get_or_make_dir(out, dir_path)
    d.cd()
    h.Write(hname)

out.Close()
print(f"Scritti {len(summed)} oggetti in AnalysisResults_merged.root")
print(f"Classi/oggetti saltati: {len(skipped)}")