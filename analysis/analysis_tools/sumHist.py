import ROOT
import os
import glob

# --- Configurazione ---
folder_path = "/home/feriorob/data/PPXi/testPPXi_femtoDream2023_pass4/Raffa_test_new/Analysis_3body_22-23-24_noCPR_TESTBUG"
file_pattern = "AnalysisResults_ME*part.root"

output_file = os.path.join(folder_path, "summed_ME_Raffa_new.root")

# --- Trova tutti i file che matchano il pattern nella cartella ---
file_list = sorted(glob.glob(os.path.join(folder_path, file_pattern)))

if not file_list:
    print("Nessun file trovato in", folder_path)
    exit()

print(f"Trovati {len(file_list)} file:")
for f in file_list:
    print(" -", f)

# Dizionario: percorso_interno -> istogramma sommato
sums = {}
# Lista per mantenere l'ordine di prima apparizione (utile solo per stampe/debug)
order = []


def walk_and_sum(tdirectory, path_prefix):
    """Naviga ricorsivamente una TDirectory (o TFile) e somma tutti gli istogrammi trovati."""
    for key in tdirectory.GetListOfKeys():
        # Se ci sono cicli (piu' versioni dello stesso oggetto), prendo solo l'ultima versione
        if key.GetCycle() != tdirectory.GetListOfKeys().At(tdirectory.GetListOfKeys().IndexOf(key)).GetCycle():
            pass  # placeholder, gestito comunque da ReadObj sull'ultima key

        obj = key.ReadObj()
        if obj is None:
            continue

        full_path = f"{path_prefix}/{key.GetName()}" if path_prefix else key.GetName()

        if obj.InheritsFrom("TDirectory"):
            walk_and_sum(obj, full_path)
        elif obj.InheritsFrom("TH1"):  # copre TH1, TH2, TH3, TProfile, TProfile2D, ecc.
            if full_path in sums:
                sums[full_path].Add(obj)
            else:
                h = obj.Clone()
                h.SetDirectory(0)  # scollega dal file sorgente
                sums[full_path] = h
                order.append(full_path)
        # altri tipi di oggetto (TTree, TList, ecc.) vengono ignorati


# --- Somma degli istogrammi su tutti i file ---
for fname in file_list:
    f = ROOT.TFile.Open(fname)
    if not f or f.IsZombie():
        print(f"Attenzione: impossibile aprire {fname}, salto.")
        continue

    print("Processo:", fname)
    walk_and_sum(f, "")
    f.Close()

if not sums:
    print("Nessun istogramma sommato: controlla i percorsi.")
    exit()

print(f"Trovati {len(sums)} istogrammi unici da scrivere.")

# --- Scrittura del file di output, ricreando la stessa struttura di cartelle ---
out = ROOT.TFile(output_file, "RECREATE")


def get_or_make_dir(path):
    """Data una stringa tipo 'a/b/c', naviga/crea le sottocartelle a partire da 'out'
    e ritorna la TDirectory finale."""
    current = out
    if path == "":
        return current
    for part in path.split("/"):
        d = current.GetDirectory(part)
        if not d:
            d = current.mkdir(part)
        current = d
    return current


for full_path in order:
    h = sums[full_path]
    dir_path, name = os.path.split(full_path)
    target_dir = get_or_make_dir(dir_path)
    target_dir.cd()
    h.Write(name)

out.Close()
print("Fatto: tutti gli istogrammi sommati sono stati salvati in", output_file)