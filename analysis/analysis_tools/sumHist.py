import ROOT

# --- Configurazione ---
file_pattern = "AnalysisResults_ME{}.root"
n_range = range(6, 15)  # da 6 a 14 inclusi

# Percorso della directory dentro il file ROOT (es. "dir1/dir2/dir3")
dir_path = "PATH/DENTRO/IL/FILE"
hist_name = "NomeIstogramma"

# --- Somma degli istogrammi ---
h_sum = None

for n in n_range:
    fname = file_pattern.format(n)
    f = ROOT.TFile.Open(fname)
    if not f or f.IsZombie():
        print(f"Attenzione: impossibile aprire {fname}, salto.")
        continue

    obj = f.Get(f"{dir_path}/{hist_name}")
    if not obj:
        print(f"Attenzione: istogramma non trovato in {fname}, salto.")
        f.Close()
        continue

    h = obj.Clone()
    h.SetDirectory(0)  # scollega dall'oggetto file, altrimenti sparisce alla chiusura

    if h_sum is None:
        h_sum = h
    else:
        h_sum.Add(h)

    f.Close()

# --- Salvataggio del risultato ---
if h_sum is not None:
    out = ROOT.TFile("summed_histogram.root", "RECREATE")
    h_sum.Write("h_sum")
    out.Close()
    print("Fatto: istogramma sommato salvato in summed_histogram.root")
else:
    print("Nessun istogramma sommato: controlla i percorsi.")