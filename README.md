# Simulazione di volo del razzo SyLEx bistadio (ArianeGroup)

Simulazione numerica in **C++** del profilo di volo del razzo sonda bistadio **SyLEx**, e rappresentazione delle sluzioni sottoforma di grafici. Il progetto ha lo scopo di mostrare come rimuovendo le assunzioni semplificative e introducendo le principali variabili aerodinamiche, propulsive e gravitazionali si possa ottenere un modello sempre più complesso ma anche più realistico

## Caratteristiche del modello fisico

* **Propulsione bistadio e massa variabile:** modellazione della spinta, dell'impulso specifico ($I_{sp}$), del consumo di propellente e della separazione tra primo stadio, secondo stadio e carico utile (*1° e 2° Burnout*).
* **Curvatura terrestre e gravità:** calcolo della quota reale sul livello del mare e della gittata al suolo (*downrange*) tenendo conto del raggio terrestre ($R_E$) e della variazione gravitazionale con la quota.
* **Atmosfera standard e aerodinamica supersonica:** profilo continuo di densità e temperatura con l'altitudine, calcolo del **numero di Mach** lungo la traiettoria e determinazione dell'**angolo d'urto obliquo ($\beta$)** sull'ogiva.
* **Analisi di missione e sensitività:**
  * Calcolo automatico dell'**apogeo** e della durata della fase di **microgravità** sopra la Linea di Kármán ($100\text{ km}$).
  * Studio parametrico al variare dell'angolo di inclinazione iniziale della rampa ($82^\circ - 90^\circ$).

## Struttura del repository in C++

* `main.cpp` – Programma principale ed esportazione dei risultati in formato CSV.
* `equazioni_di_moto_razzo_balistico.hpp` / `.cpp` – Equazioni del moto e solutore numerico Runge-Kutta Dormand-Prince (`ode45_solver`) implementato in C++.
* `drag_coefficient_razzo_balistico.hpp` / `.cpp` – Modulo aerodinamico del coefficiente di resistenza.
* `obliqueshock_beta_razzo_balistico.hpp` / `.cpp` – Modulo gasdinamico per l'urto obliquo.
* `plot_razzo_balistico.py` – Script Python (`matplotlib`, `pandas`, `numpy`) per la visualizzazione ed esportazione automatica dei grafici.

## Output generati

### 1. Profilo di volo
![Profilo di Volo SyLEx](traiettoria_sylex.png)

### 2. Andamento del numero di Mach con la quota
![Relazione Quota e Mach](quota_Mach.png)

### 3. Analisi di sensitività sull'angolo di rampa
![Sensibilità Apogeo](sensibilita_apogeo.png)

### 4. Aerodinamica supersonica: angolo d'urto obliquo $\beta$
![Angolo d'urto obliquo Beta](beta_Mach.png)

## Requisiti ed esecuzione

### Software utilizzati:
1. Embarcadero Dev-C++ 6.3
2. Python 3.15 (64-bit)

## Note e Disclaimer
Questo progetto è una simulazione numerica sviluppata a scopo ricerca personale, basata esclusivamente su dati tecnici pubblici del razzo sonda **SyLEx** (ArianeGroup). Il codice non è affiliato, approvato né associato ad ArianeGroup.
