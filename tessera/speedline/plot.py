"""Plot the archived NASA data and settled CFD operating points at design speed."""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

t = Path(__file__).resolve().parent.parent
r = json.loads((t / "speedline/result.json").read_text())
rows = []
for key, record in r["records"].items():
    station = record["results"]
    accepted = record["steady"] and abs(station["imbalance"]) <= 0.01
    rows.append((int(key[1:]), accepted, station["massFlow"], station["PR"], station["TR"], station["eta"]))

exp=list(csv.DictReader(line for line in (t/'reference_data/speedline_100pct.csv').read_text().splitlines() if not line.startswith('#')))
good=[x for x in rows if x[1]]
assert len(rows)==10 and len(good)==5
fig,axes=plt.subplots(1,2,figsize=(10.5,4),layout='constrained')
for ax, key,col,title in zip(axes,['total_pressure_ratio','adiabatic_efficiency'],[3,5],['Total pressure ratio','Adiabatic efficiency']):
    ax.plot([float(x['massflow_kg_s']) for x in exp],[float(x[key]) for x in exp],'.-',c='#405468',lw=1.3,label='NASA isolated rotor')
    ax.plot([x[2] for x in good],[x[col] for x in good],'s-',c='#007876',lw=1.5,label='Tessera · 5 settled points')
    ax.plot(.98*r['results']['chokeMassFlow'],r['results']['PR98' if col==3 else 'eta98'],marker='D',mfc='white',mec='#ba4626',ls='none',label='98% of computed choke')
    ax.set_title(title,loc='left',weight='bold');ax.set_xlabel('Whole-annulus mass flow (kg/s)')
    ax.grid(axis='y',alpha=.22);ax.spines[['top','right']].set_visible(False)
axes[0].legend(frameon=False,fontsize=8)
fig.savefig(t/'images/speedline_design.png',dpi=170);plt.close(fig)
