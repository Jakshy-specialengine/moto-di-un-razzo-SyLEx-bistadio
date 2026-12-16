import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

traj = pd.read_csv("sylex_traiettoria.csv")
ev = pd.read_csv("sylex_eventi.csv").set_index("evento")
sens = pd.read_csv("apogeo_sensibilita.csv")

# --- FIGURA 1: Profilo di Volo ---
plt.figure(figsize=(9, 5), facecolor="w")
x_suolo = np.linspace(-50, traj["downrange_km"].max() * 1.15, 500)
plt.plot(x_suolo, np.zeros_like(x_suolo), "r-", linewidth=1.5, label="Superficie Terrestre (0 km)")
plt.axhline(100, linestyle="--", color=[0.5, 0.5, 0.5], linewidth=1, label="Linea di Kármán (100 km)")
plt.plot(traj["downrange_km"], traj["quota_km"], "b-", linewidth=2, label="Traiettoria SyLEx")

plt.plot(ev.loc["b1", "x_km"], ev.loc["b1", "y_km"], "ko", markerfacecolor="y", markersize=6,
         label=f'1° Burnout ({ev.loc["b1", "y_km"]:.1f} km)')
plt.plot(ev.loc["b2", "x_km"], ev.loc["b2", "y_km"], "ko", markerfacecolor="m", markersize=6,
         label=f'2° Burnout ({ev.loc["b2", "y_km"]:.1f} km)')
plt.plot(ev.loc["apogeo", "x_km"], ev.loc["apogeo", "y_km"], "ro", markerfacecolor="r", markersize=8,
         label=f'Apogeo ({ev.loc["apogeo", "y_km"]:.1f} km)')
plt.plot(ev.loc["atterraggio", "x_km"], 0, "go", markerfacecolor="g", markersize=8,
         label=f'Atterraggio ({ev.loc["atterraggio", "x_km"]:.0f} km)')

plt.title(f'Profilo di Volo SyLEx Block 2 | Apogeo: {ev.loc["apogeo", "y_km"]:.0f} km | Microgravità: {ev.loc["apogeo", "valore_extra"]:.1f} min', fontsize=12)
plt.xlabel("Gittata al suolo - Downrange (km)", fontsize=11)
plt.ylabel("Quota sul livello del mare (km)", fontsize=11)
plt.xlim([-20, traj["downrange_km"].max() * 1.1])
plt.ylim([-20, ev.loc["apogeo", "y_km"] * 1.15])
plt.legend(loc="upper right", fontsize=9.5)
plt.grid(True)
plt.tight_layout()
plt.savefig("traiettoria_sylex.png", dpi=300)

# --- FIGURA 2: Relazione fra quota e Mach ---
plt.figure(figsize=(8, 5), facecolor="w")
plt.plot(traj["mach"], traj["quota_km"], label="Traiettoria")
plt.axhline(0, linestyle="--", color=[0.8, 0.1, 0.1], linewidth=1.8, label="Superficie Terrestre (0 km)")
plt.axhline(100, linestyle="--", color=[0.5, 0.5, 0.5], linewidth=1.2, label="Linea di Kármán (100 km)")

plt.plot(ev.loc["lancio", "mach"], ev.loc["lancio", "y_km"], "ko", markerfacecolor="y", markersize=8, label="Lancio")
plt.plot(ev.loc["atterraggio", "mach"], ev.loc["atterraggio", "y_km"], "ko", markerfacecolor="r", markersize=8, label="Impatto")
plt.plot(ev.loc["b2", "mach"], ev.loc["b2", "y_km"], "ko", markerfacecolor="lightskyblue", markersize=8,
         label=f'2° Burnout (M = {ev.loc["b2", "mach"]:.2f})')
plt.plot(ev.loc["mach_max", "mach"], ev.loc["mach_max", "y_km"], "ko", markerfacecolor="g", markersize=8,
         label=f'Mach Max (M = {ev.loc["mach_max", "mach"]:.2f})')

plt.xlabel("Numero di Mach")
plt.ylabel("Quota sul livello del mare (km)")
plt.xlim([-1, 10])
plt.ylim([-20, 120])
plt.legend(loc="center left")
plt.grid(True)
plt.title("Relazione fra quota e Mach")
plt.tight_layout()
plt.savefig("quota_Mach.png", dpi=300)

# --- FIGURA 3: Sensibilità apogeo ---
plt.figure(figsize=(8, 5), facecolor="w")
plt.plot(sens["inclinazione_deg"], sens["apogeo_km"], "bo", markersize=3.5)
plt.xlabel("Inclinazione iniziale (deg)")
plt.ylabel("Apogeo (km)")
plt.grid(True)
plt.title("Sensibilità dell'apogeo rispetto all'inclinazione della rampa")
plt.tight_layout()
plt.savefig("sensibilita_apogeo.png", dpi=300)

# --- FIGURA 4: Beta in funzione del numero di Mach ---
plt.figure(figsize=(8, 5), facecolor="w")
plt.plot(traj["mach"], traj["beta_deg"], "b-", label="Urto obliquo (traiettoria)")
plt.axhline(ev.loc["atterraggio", "valore_extra"], color="k", linewidth=1.5, label="Angolo beta a Mach infinito")
plt.xlabel("Numero di Mach (M)")
plt.ylabel(r"Angolo d'urto $\beta$ (deg)")
plt.ylim([0, 95])
plt.legend()
plt.grid(True)
plt.title("Beta in funzione del numero di Mach")
plt.tight_layout()
plt.savefig("beta_Mach.png", dpi=300)

plt.show()
