import os

# --- CONFIGURAZIONE ---------------------------------------------------------
# I 6 file in ordine: la riga i-esima dello yaml corrisponde al file i-esimo.
files = [
    "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_CombinedFit_Syst_50_bin1Components_MARTINsi.txt",
    "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_CombinedFit_Syst_50_bin2Components_MARTINsi.txt",
    "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_CombinedFit_Syst_50_bin3Components_MARTINsi.txt",
    "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_CombinedFit_Syst_50_bin4Components_MARTINsi.txt",
    "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_CombinedFit_Syst_50_bin5Components_MARTINsi.txt",
    "/home/feriorob/PhD_analysis/analysis/analysis_output_files/CoulomStudies/FinalResults/CF_pipi_CombinedFit_Syst_50_bin6Components_MARTINsi.txt",
]
out_dir = "final_yaml_files"
# ----------------------------------------------------------------------------

os.makedirs(out_dir, exist_ok=True)

# data[config] = {"Rp": [[val, err], ...], "Rr": [[val, err], ...]}
data = {}
config_order = []  # per mantenere l'ordine originale

for fname in files:
    with open(fname) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split()
            # colonne: config p f_res lambdaFlat r_p err_r_p r_r err_r_r chi2 ndf valid
            config = cols[0]
            r_p, err_r_p = cols[4], cols[5]
            r_r, err_r_r = cols[6], cols[7]

            if config not in data:
                data[config] = {"Rp": [], "Rr": []}
                config_order.append(config)

            data[config]["Rp"].append([r_p, err_r_p])
            data[config]["Rr"].append([r_r, err_r_r])


def format_block(name, rows):
    lines = [f"{name}: ["]
    for val, err in rows:
        lines.append(f"    [{val}, {err}],")
    lines.append("]")
    return "\n".join(lines)


for config in config_order:
    n_p = len(data[config]["Rp"])
    if n_p != len(files):
        print(f"ATTENZIONE: {config} ha {n_p} righe invece di {len(files)}")

    content = (
        format_block("Rp", data[config]["Rp"])
        + "\n"
        + format_block("Rr", data[config]["Rr"])
        + "\n"
    )
    with open(os.path.join(out_dir, f"{config}.yaml"), "w") as f:
        f.write(content)

print(f"Creati {len(config_order)} file yaml in '{out_dir}/'")