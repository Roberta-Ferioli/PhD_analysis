// Macro ROOT: estrae una TF1 da un canvas salvato in un file .root,
// la campiona in un TGraph, fitta il grafico con la sola gaussiana source
// (S(r) = 4*pi*r^2*(4*pi*r0^2)^-1.5*exp(-r^2/(4*r0^2)), r0 positivo e libero),
// stampa r0 e salva grafico+fit in un PNG con l'asse y fisso fino a 0.04.
//
// Uso da terminale:
//   root -l -b -q 'estrai_sigma.C("file.root", "nome_canvas", "nome_tf1")'
//
// Se non specifichi il nome del canvas, la macro prende il primo TCanvas
// trovato nel file. Il nome della TF1 invece va specificato quando sul
// canvas ce ne sono diverse (altrimenti prende la prima che trova).

void sigmaExtration(const char* filename = "file.root", const char* canvasName = "", const char* funcName = "") {

    // 1) Apri il file .root
    TFile *f = TFile::Open(filename, "READ");
    if (!f || f->IsZombie()) {
        printf("ERRORE: impossibile aprire il file %s\n", filename);
        return;
    }

    // 2) Prendi il canvas (per nome se fornito, altrimenti il primo trovato)
    TCanvas *c = nullptr;
    if (canvasName && canvasName[0] != '\0') {
        c = (TCanvas*)f->Get(canvasName);
    }
    if (!c) {
        TIter nextKey(f->GetListOfKeys());
        TKey *key;
        while ((key = (TKey*)nextKey())) {
            if (TString(key->GetClassName()) == "TCanvas") {
                c = (TCanvas*)key->ReadObj();
                break;
            }
        }
    }
    if (!c) {
        printf("ERRORE: nessun TCanvas trovato nel file\n");
        f->Close();
        return;
    }
    printf("Canvas trovato: %s\n", c->GetName());

    // 3) Prendi la TF1 dalle primitive del canvas (per nome, se specificato)
    TF1 *func = nullptr;
    TIter nextPrim(c->GetListOfPrimitives());
    TObject *obj;

    if (funcName && funcName[0] != '\0') {
        // cerca la TF1 con quel nome esatto
        while ((obj = nextPrim())) {
            if (obj->InheritsFrom("TF1") && TString(obj->GetName()) == funcName) {
                func = (TF1*)obj;
                break;
            }
        }
        if (!func) {
            printf("ERRORE: nessuna TF1 di nome \"%s\" trovata sul canvas %s\n", funcName, c->GetName());
            printf("TF1 disponibili su questo canvas:\n");
            TIter listPrim(c->GetListOfPrimitives());
            while ((obj = listPrim())) {
                if (obj->InheritsFrom("TF1")) printf("  - %s\n", obj->GetName());
            }
            f->Close();
            return;
        }
    } else {
        // nessun nome specificato: prende la prima TF1 trovata (e avvisa se ce ne sono altre)
        int nFound = 0;
        while ((obj = nextPrim())) {
            if (obj->InheritsFrom("TF1")) {
                if (!func) func = (TF1*)obj;
                nFound++;
            }
        }
        if (!func) {
            printf("ERRORE: nessuna TF1 trovata sul canvas %s\n", c->GetName());
            f->Close();
            return;
        }
        if (nFound > 1) {
            printf("ATTENZIONE: trovate %d TF1 su questo canvas, uso \"%s\".\n", nFound, func->GetName());
            printf("Se non e' quella giusta, ripeti specificando il nome come terzo argomento.\n");
        }
    }
    printf("TF1 trovata: %s (range %.3f - %.3f)\n",
           func->GetName(), func->GetXmin(), func->GetXmax());

    // 4) Crea un TGraph campionando la TF1
    const int npoints = 200;
    double xmin = func->GetXmin();
    double xmax = func->GetXmax();

    TGraph *gr = new TGraph(npoints);
    for (int i = 0; i < npoints; i++) {
        double x = xmin + i * (xmax - xmin) / (npoints - 1);
        gr->SetPoint(i, x, func->Eval(x));
    }
    gr->SetTitle("Campionamento TF1;x;f(x)");
    gr->SetMarkerStyle(20);
    gr->SetMarkerSize(0.6);

    // 5) Fitta il grafico con la sola gaussiana source:
    //    f(r) = 4*pi*r^2 * (4*pi*r0^2)^-1.5 * exp(-r^2/(4*r0^2))
    //    con r0 = par[0] libero (e positivo)
    TF1 *sourceFit = new TF1("sourceFit",
        "4.*TMath::Pi()*x*x*pow(4.*TMath::Pi()*[0]*[0],-1.5)*exp(-(x*x)/(4.*[0]*[0]))",
        xmin, xmax);
    sourceFit->SetParName(0, "r0");
    sourceFit->SetParameter(0, 1.1);   // r0 atteso ~1.1 (correggi qui se intendevi un altro valore, es. 11)
    sourceFit->SetParLimits(0, 1e-3, 50.); // r0 deve essere positivo
    gr->Fit(sourceFit, "QB"); // "Q" = quiet, "B" = rispetta i limiti dei parametri (SetParLimits)

    double r0    = sourceFit->GetParameter(0);
    double r0Err = sourceFit->GetParError(0);

    // 6) Output di r0
    printf("\n===> r0 = %f (+/- %f)\n\n", r0, r0Err);

    // 7) Salva grafico + fit in un PNG, con asse y fisso fino a 0.04
    TCanvas *cout = new TCanvas("cout", "Grafico e fit sorgente", 800, 600);
    gr->Draw("AP");
    gr->GetYaxis()->SetRangeUser(0., 0.04);

    sourceFit->SetLineColor(kRed);
    sourceFit->Draw("same");

    cout->SaveAs("fit_source.png");

    f->Close();
}