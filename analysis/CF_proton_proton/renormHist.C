void renormHist(const char* infile = "/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/Fit_r0_1000.root",
                         const char* histname = "hPosterior_r0",
                         const char* outfile = "/home/feriorob/PhD_analysis/analysis/output_files/CF_pp_outputs/CF_pp_mid_steps/Fit_r0_1000Renorm.root") {

    // Apri file input
    TFile* fin = TFile::Open(infile, "READ");
    if (!fin || fin->IsZombie()) {
        std::cout << "Errore apertura file input" << std::endl;
        return;
    }
    TH1* h = (TH1*)fin->Get(histname);
    if (!h) {
        std::cout << "Istogramma non trovato" << std::endl;
        return;
    }
    TH1* h_norm = (TH1*)h->Clone("h_norm");

    // Normalizzazione (usa "width" se bin variabili!)
    double integral = h_norm->Integral("width");

    if (integral != 0)
        h_norm->Scale(1.0 / integral);
    else {
        std::cout << "Integrale nullo!" << std::endl;
    }

    TFile* fout = TFile::Open(outfile, "RECREATE");

    h_norm->Write();
    fout->Close();
    fin->Close();
}