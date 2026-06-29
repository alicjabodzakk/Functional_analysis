import pandas as pd
from scipy.stats import hypergeom
from goatools.obo_parser import GODag
from goatools.anno.gaf_reader import GafReader
from collections import defaultdict
import matplotlib.pyplot as plt
import networkx as nx

try:
    with open("go_data/proteins_all.txt", "r") as f:
        zbior_N = set(line.strip() for line in f if line.strip())

    with open("go_data/proteins_selected.txt", "r") as f:
        zbior_M = set(line.strip() for line in f if line.strip())
except FileNotFoundError as e:
    print(f"\nBŁĄD: Nie znaleziono pliku.\nSzczegóły: {e}")
    exit()

N = len(zbior_N)
M = len(zbior_M)

print(f" -> Całkowita populacja (N): {N} białek")
print(f" -> Wyselekcjonowane białka (M): {M} białek")

try:
    # Ładujemy strukturę pojęć
    obodag = GODag("go_data/gene_ontology_ext.obo")
    # Ładujemy adnotacje w formacie GAF
    objanno = GafReader("go_data/gene_association.goa_human/gene_association.goa_human")
except Exception as e:
    print(f"\nBŁĄD wczytywania baz.\nSzczegóły: {e}")
    exit()

go_do_bialek = defaultdict(set)

# Przechodzimy przez powiązania
for assoc in objanno.associations:
    go_id = assoc.GO_ID
    nazwa_bialka = assoc.DB_Symbol

    if go_id in obodag:
        if obodag[go_id].namespace == 'biological_process':
            go_do_bialek[go_id].add(nazwa_bialka)

poziom_istotnosci = 0.05
wyniki = []

for go_id, geny_w_procesie in go_do_bialek.items():
    N_t = len(geny_w_procesie)

    # Szukamy części wspólnej
    wspolne_geny = zbior_M.intersection(geny_w_procesie)
    M_t = len(wspolne_geny)

    # Wykonujemy test, jeśli znaleziono powiązania
    if M_t > 0:
        p_value = hypergeom.sf(M_t - 1, N, N_t, M)
        # Jeśli p-value < 0.05 -> mamy nadreprezentację
        if p_value < poziom_istotnosci:
            wyniki.append({
                "GO ID": go_id,
                "Proces": obodag[go_id].name,
                "N_t (wszystkie w procesie)": N_t,
                "M_t (trafienia)": M_t,
                "p-value": p_value,
                "Zaangażowane białka": ", ".join(wspolne_geny)
            })

if not wyniki:
    print("\nBrak nadreprezentowanych procesów (żadne p nie było mniejsze niż 0.05).")
    exit()

tabela_wynikow = pd.DataFrame(wyniki)
tabela_wynikow = tabela_wynikow.sort_values(by="p-value")
nazwa_pliku_wynikowego = "analiza_nadreprezentacji_wyniki.xlsx"
tabela_wynikow.to_excel(nazwa_pliku_wynikowego, index=False)

if not wyniki:
    print("Brak wyników do wygenerowania tabel.")
else:
    paleta_kolorow = ['#FFD1DC', '#AEC6CF', '#B39EB5', '#FFB347', '#D1E8E2', '#FAD02E']
    dane_do_tabeli = []
    kolory_wierszy = []

    for index, row in tabela_wynikow.reset_index(drop=True).iterrows():
        nazwa_procesu = row['Proces']
        kolor = paleta_kolorow[index % len(paleta_kolorow)]
        wspolne_geny = list(zbior_M.intersection(go_do_bialek[row['GO ID']]))
        for gen in wspolne_geny:
            dane_do_tabeli.append([gen, nazwa_procesu])
            kolory_wierszy.append(kolor)

    if dane_do_tabeli:
        df_kolorowy = pd.DataFrame(dane_do_tabeli,
                                   columns=["Wyselekcjonowane Białko (Gen)", "Nadreprezentowany Proces Biologiczny"])
        def podswietl_wiersze(row):
            kolor = kolory_wierszy[row.name]
            return [f'background-color: {kolor}'] * len(row)

        styled_df = df_kolorowy.style.apply(podswietl_wiersze, axis=1)
        nazwa_excel = "nadreprezentowane_kolorowe.xlsx"
        styled_df.to_excel(nazwa_excel, index=False)
        print(f"    [Zapisano]: {nazwa_excel}")
        kolory_komorek_png = [[kolor, kolor] for kolor in kolory_wierszy]
        wysokosc_obrazka = len(dane_do_tabeli) * 0.35 + 2

        fig, ax = plt.subplots(figsize=(12, wysokosc_obrazka))
        ax.axis('tight')
        ax.axis('off')

        tabela = ax.table(
            cellText=dane_do_tabeli,
            cellColours=kolory_komorek_png,
            colLabels=["Wyselekcjonowane Białko (Gen)", "Nadreprezentowany Proces Biologiczny"],
            colColours=["#E0E0E0", "#E0E0E0"],
            loc='center',
            cellLoc='center'
        )

        tabela.auto_set_font_size(False)
        tabela.set_fontsize(11)
        tabela.scale(1.2, 1.8)

        for (row, col), cell in tabela.get_celld().items():
            if row == 0:
                cell.set_text_props(weight='bold')

        nazwa_png = "kolorowa_tabelka_bialek.png"
        plt.savefig(nazwa_png, dpi=300, bbox_inches='tight')
        print(f"    [Zapisano obraz PNG]: {nazwa_png}")
