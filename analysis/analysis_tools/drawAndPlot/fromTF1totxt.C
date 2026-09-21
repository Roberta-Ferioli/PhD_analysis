void fromTF1totxt(const char* rootFileName = "file.root",
                            const char* canvasName = "nome_del_canvas",
                            const char* outputTxtName = "output.txt",
                            int nPoints = 200)
{
    // --- Apri il file ROOT ---
    TFile *inputFile = TFile::Open(rootFileName, "read");
    if (!inputFile || inputFile->IsZombie()) {
        std::cerr << "Errore: impossibile aprire " << rootFileName << std::endl;
        return;
    }

    // --- Recupera il canvas ---
    TCanvas *c = (TCanvas*)inputFile->Get(canvasName);
    if (!c) {
        std::cerr << "Errore: canvas '" << canvasName << "' non trovato nel file!" << std::endl;
        inputFile->Close();
        return;
    }

    // --- Estrai tutte le TF1 dal canvas ---
    std::vector<TF1*> functions;
    TList *primitives = c->GetListOfPrimitives();
    TIter next(primitives);
    TObject *obj;
    while ((obj = next())) {
        if (obj->InheritsFrom("TF1")) {
            functions.push_back((TF1*)obj);
            std::cout << "Trovata funzione: " << obj->GetName()
                       << " (titolo: " << obj->GetTitle() << ")" << std::endl;
        }
    }

    if (functions.size() != 5) {
        std::cerr << "Attenzione: trovate " << functions.size()
                   << " funzioni invece di 5. Controlla il canvas." << std::endl;
        if (functions.empty()) {
            inputFile->Close();
            return;
        }
    }

    // --- Determina il range comune in x (usa la prima funzione come riferimento) ---
    double xmin, xmax;
    functions[0]->GetRange(xmin, xmax);
    std::cout << "Range x usato: [" << xmin << ", " << xmax << "]" << std::endl;

    // --- Apri il file di output ---
    std::ofstream outfile(outputTxtName);
    if (!outfile.is_open()) {
        std::cerr << "Errore: impossibile creare " << outputTxtName << std::endl;
        inputFile->Close();
        return;
    }

    // --- Scrivi l'header con i titoli delle funzioni ---
    outfile << "x";
    for (size_t i = 0; i < functions.size(); i++) {
        std::string title = functions[i]->GetTitle();
        if (title.empty()) title = functions[i]->GetName(); // fallback se titolo vuoto
        outfile << "\t" << title;
    }
    outfile << "\n";

    // --- Scrivi i valori, un punto x per riga ---
    double step = (xmax - xmin) / (nPoints - 1);
    outfile << std::scientific << std::setprecision(8);

    for (int i = 0; i < nPoints; i++) {
        double xval = xmin + i * step;
        outfile << xval;
        for (size_t j = 0; j < functions.size(); j++) {
            double yval = functions[j]->Eval(xval);
            outfile << "\t" << yval;
        }
        outfile << "\n";
    }

    outfile.close();
    inputFile->Close();

    std::cout << "File di output creato: " << outputTxtName << std::endl;
}