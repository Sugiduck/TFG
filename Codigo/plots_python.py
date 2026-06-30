def plot_ef_mult():
    import os
    import subprocess
    import matplotlib.pyplot as plt
    from matplotlib.ticker import (MultipleLocator, AutoMinorLocator)
    import pandas as pd

    
    datasets = ["40GeV_sample", "60GeV_sample", "80GeV_sample"]
    
    for dataset in datasets:
        if not os.path.exists("./out/ef_mult_" + dataset + ".txt"):
            subprocess.run(f"""root -q 'seleccion_general.C("{dataset}")'""", shell=True)
            subprocess.run(f"""root -q 'clusterizacion.C("{dataset}")'""", shell=True)
            subprocess.run([f"""root -q 'eficiencia_multiplicidad.C("{dataset}")'"""], shell=True)
    
    fig, axs = plt.subplots(2, figsize=(5, 4), dpi=300)
    ax_ef = axs[0]
    ax_mult = axs[1]

    options = {
        "marker": "o",
        "markerfacecolor": None,
        "markersize": 4,
        "markeredgewidth": 1,
        "linestyle": ""
        }
    
    all_ef = []
    all_mult = []
    for i, dataset in enumerate(datasets):
        filepath = f"./out/ef_mult_{dataset}.txt"
        data = pd.read_csv(filepath, delimiter = r"\s+")

        data = data.to_numpy()
        chamber = data[:,0]
        ef = data[:,1]
        all_ef.append(ef)
        mult = data[:,2]
        all_mult.append(mult)

        ax_ef.plot(chamber, ef, label = f"{dataset[:2]} GeV", **options)
        ax_mult.plot(chamber, mult, label = f"{dataset[:2]} GeV", **options)
        
    ax_ef.grid(True)
    ax_mult.grid(True)
    ax_ef.set_box_aspect(.35)
    ax_mult.set_box_aspect(.35)
    ax_ef.xaxis.set_minor_locator(MultipleLocator(1))
    ax_ef.yaxis.set_minor_locator(MultipleLocator(0.05))
    ax_mult.xaxis.set_minor_locator(MultipleLocator(1))
    ax_mult.yaxis.set_minor_locator(MultipleLocator(0.1))
    ax_ef.legend()

    ax_ef.set_ylim(0, 1.03)
    ax_mult.set_ylim(1, 3)

    ax_ef.set_ylabel("Eficiencia")
    ax_mult.set_xlabel("Número de cámara")
    ax_mult.set_ylabel("Multiplicidad")

    fig.savefig("./images/ef_mult_long.png")
    
def plot_hist_hit():
    import ROOT
    import numpy as np
    import matplotlib.pyplot as plt
    
    histfile = ROOT.TFile("./out/histfile.root")
    datasets = ["40GeV_sample", "60GeV_sample", "80GeV_sample"]
    
    fig, ax = plt.subplots()
    
    for dataset in datasets:
        hhit = histfile.Get("hist_hit_all_" + dataset)
        
        nbins = hhit.GetNbinsX()
        values = np.array([
            hhit.GetBinContent(i)
            for i in range(1, nbins + 1)
        ])

        edges = np.array([
            hhit.GetBinLowEdge(i)
            for i in range(1, nbins + 2)
        ])
        
        ax.stairs(values, edges, fill = True, alpha = 0.25, label = dataset)
        
    ax = plt.gca()
    ax.set_yscale("log")
    ax.set_xlabel("Número de hits")
    ax.set_ylabel("Número de sucesos")
    
    plt.legend()
    plt.savefig("./images/hist_hit_all_datasets.png")


plot_ef_mult()
plot_hist_hit()
