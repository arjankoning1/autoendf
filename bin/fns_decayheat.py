"""CoNDERC FNS decay heat using OpenMC's CRAM48 depletion solver.

Prescribed spectrum; no transport histories. First-order activation of the
actual initial sample nuclides, full radioactive decay closure. All variants
share one decay chain and fixed background evaluations.
"""
import csv
from dataclasses import dataclass
from decimal import Decimal
import hashlib
from io import StringIO
import json
import math
import os
from pathlib import Path
import re
import shutil
import tempfile
from types import SimpleNamespace
import xml.etree.ElementTree as ET

from plot_styles import library_line_style

LABELS = (("NEW", None), ("TENDL-2025", "tendl.2025"),
          ("ENDF/B-VIII.1", "endfb8.1"), ("JEFF-4.0", "jeff4.0"),
          ("JENDL-5.0", "jendl5.0"))
UNITS = {k: Decimal(v) for k, v in (("SECS", 1), ("MINS", 60),
         ("HOURS", 3600), ("DAYS", 86400), ("YEARS", 31557600))}
ELEMENTS = (" H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split()
Z = {s: i for i, s in enumerate(ELEMENTS, 1)}
AVOGADRO = 6.02214076e23
EV_TO_MICROW = 1.602176634e-13
# Emitted (Z,A), for exclusive reaction MTs with a unique heavy residual.
EMITTED = {16:(0,2),17:(0,3),22:(2,5),23:(6,13),24:(2,6),
    25:(2,7),28:(1,2),29:(4,9),30:(4,10),32:(1,3),33:(1,4),
    34:(2,4),35:(5,11),36:(5,12),37:(0,4),41:(1,3),42:(1,4),
    44:(2,3),45:(3,6),102:(0,0),103:(1,1),104:(1,2),
    105:(1,3),106:(2,3),107:(2,4),108:(4,8),109:(6,12),
    111:(2,2),112:(3,5),113:(4,10),114:(4,9),115:(2,3),
    116:(2,4),117:(3,6)}
# ENDF MT 35 is (n,nd2alpha), and 36 is (n,nt2alpha).
# MT 113 is (n,t2alpha) = 5,11; 114 is (n,d2alpha) = 5,10.
EMITTED.update({35:(5,11),36:(5,12),113:(5,11),114:(5,10)})

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def dump(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n")

@dataclass
class Case:
    name: str
    deck: Path
    spectrum: Path
    experiment: Path

def discover(inputs, experiments):
    root = inputs / "FNS-DecayHeat"
    manifest = root / "conderc_manifest.json"
    if manifest.is_file():
        data = json.loads(manifest.read_text())
        if data.get("schema") not in ("conderc-fns-source-1", "conderc-fns-source-2"):
            raise ValueError(f"Unknown FNS installation manifest schema: {manifest}")
        repo = inputs.parent.parent
        seen = set()
        for record in data["cases"]:
            name = record["case"]
            if not re.fullmatch(r"[A-Za-z0-9_+.-]+", name) or name in (".","..") or name in seen:
                raise ValueError(f"Unsafe or duplicate FNS case: {name}")
            seen.add(name)
            paths = [repo / item["path"] for item in record["files"]]
            if any(not p.resolve().is_relative_to(repo.resolve()) for p in paths):
                raise ValueError(f"FNS manifest path escapes checkout: {name}")
            deck = [p for p in paths if p.suffix==".i"]
            flux = [p for p in paths if p.name.endswith("_fluxes")]
            exp = [p for p in paths if p.suffix==".exp"]
            if len(deck)!=1 or len(flux)!=1 or len(exp)!=1:
                raise ValueError(f"FNS manifest does not describe one complete input pair: {name}")
            yield Case(name, deck[0], flux[0], exp[0])
        return
    for folder in sorted(root.glob("*/conderc")):
        name = folder.parent.name
        decks = sorted(folder.glob("input_*exp_*.i"))
        spectra = sorted(folder.glob("*exp_*_fluxes"))
        exp = experiments / "FNS-DecayHeat" / f"{name} Decay heat.exp"
        if len(decks) == len(spectra) == 1 and exp.is_file() and decks[0].stem.removeprefix("input_")==spectra[0].name.removesuffix("_fluxes"):
            yield Case(name, decks[0], spectra[0], exp)

def read_deck(path):
    lines = [s.split() for s in path.read_text(encoding="utf-8-sig").splitlines() if s.strip()]
    composition = {}
    mass = flux = None
    irradiation = Decimal(0)
    cooling, elapsed, phase = [], Decimal(0), None
    i = 0
    while i < len(lines):
        t = lines[i]
        key = t[0].upper()
        if key == "MASS":
            if composition:
                raise ValueError("Repeated MASS specification")
            mass = float(t[1])*1000
            for _ in range(int(t[2])):
                i += 1
                el, wt = lines[i][:2]
                if not re.fullmatch(r"[A-Za-z]{1,2}", el):
                    raise ValueError(f"Unknown sample constituent {el}")
                el = el.capitalize()
                if el not in Z or el in composition:
                    raise ValueError(f"Unknown or repeated element {el}")
                composition[el] = float(wt)
        elif key == "FLUX":
            f = float(t[1])
            if not math.isfinite(f) or f < 0:
                raise ValueError("Invalid flux")
            if f:
                if phase == "cool" or (flux is not None and f != flux):
                    raise ValueError("Repeated irradiation or changing flux unsupported")
                flux, phase = f, "irr"
            else:
                phase = "cool"
        elif key == "TIME" and phase:
            unit = t[2].upper() if len(t) > 2 else "SECS"
            # FISPACT defaults to seconds; these are following inventory
            # instructions, not time units (e.g. TIME 81 ATOMS).
            if unit in ("ATOMS", "SPECTRUM", "STEP"):
                unit = "SECS"
            if unit not in UNITS:
                raise ValueError(f"Unknown TIME unit or instruction: {unit}")
            dt = Decimal(t[1])*UNITS[unit]
            if not dt.is_finite() or dt <= 0:
                raise ValueError("Invalid schedule interval")
            if phase == "irr":
                irradiation += dt
            else:
                elapsed += dt
                cooling.append(elapsed)
        i += 1
    if not (mass and mass>0 and math.isfinite(mass) and flux and irradiation>0 and cooling and composition):
        raise ValueError("Incomplete material or schedule")
    if any(not math.isfinite(v) or v<0 for v in composition.values()) or sum(composition.values())<=0:
        raise ValueError("Invalid mass fractions")
    return mass, composition, flux, irradiation, cooling

def read_flux(path):
    values = []
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        try:
            values.extend(float(x) for x in line.split())
        except ValueError:
            break
    if len(values)==710 and values[-1]==1.0:
        values.pop()
    if len(values)!=709 or any(not 0<=f<float("inf") for f in values) or sum(values)<=0:
        raise ValueError("Expected 709 descending nonnegative group fluxes")
    return values

def read_experiment(path, cooling):
    rows = []
    padding = False
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        if line.strip():
            t,v,e = map(Decimal, line.split())
            if not all(x.is_finite() for x in (t,v,e)):
                raise ValueError("Invalid experimental measurement")
            # CoNDERC files can have trailing all-zero padding records.
            if t == 0 and v == 0 and e == 0:
                padding = True
                continue
            if padding:
                raise ValueError("Non-padding measurement after zero padding")
            if t <= 0 or e < 0:
                raise ValueError("Invalid experimental measurement")
            rows.append((t,v,e))
    if not rows or any(a[0]>=b[0] for a,b in zip(rows,rows[1:])):
        raise ValueError("Empty or unordered experiment")
    matches = []
    for unit,scale in UNITS.items():
        count = sum(any(abs(t*scale-c)<=max(Decimal("0.6"),Decimal("0.02")*c)
                        for c in cooling) for t,_,_ in rows)
        if count>=min(3,len(rows)) and count*2>=min(len(cooling),len(rows)):
            matches.append((count,unit,scale))
    matches.sort(reverse=True)
    if not matches or (len(matches)>1 and matches[0][0]==matches[1][0]):
        raise ValueError("Experimental time units cannot be identified uniquely from deck")
    _,unit,scale = matches[0]
    return unit, [(float(t*scale),float(v),float(e)) for t,v,e in rows]

def initial_atoms(composition, mass):
    from openmc.data import NATURAL_ABUNDANCE, atomic_mass
    atoms = {}
    for symbol,weight in composition.items():
        if not weight:
            continue
        isotopes = {n:a for n,a in NATURAL_ABUNDANCE.items()
                    if a>0 and re.fullmatch(symbol+r"[0-9]+",n)}
        if not isotopes:
            raise ValueError(f"No natural isotope composition for {symbol}; explicit isotope sample data required")
        g = mass*weight/sum(composition.values())
        avg = sum(atomic_mass(n)*a for n,a in isotopes.items())/sum(isotopes.values())
        for n,a in isotopes.items():
            atoms[n] = g*AVOGADRO/avg*a/sum(isotopes.values())
    return atoms

def chain_path(args):
    import openmc
    home = Path(os.environ.get("AUTOTALYS_HOME",Path.home()/"autotalys"))
    configured = args.fns_chain or os.environ.get("AUTOINTEGRAL_FNS_CHAIN") or openmc.config.get("chain_file")
    if configured:
        path = Path(configured).expanduser().resolve()
        if not path.is_file():
            raise FileNotFoundError(f"FNS decay chain not found: {path}")
        return path
    for p in (home/"autoendf/exp/chain_endfb81.xml", home/"data/chain_endfb81.xml",
              args.libraries/"decay/chain_endfb81.xml",home/"autoendf/exp/chain_endfb80.xml"):
        if p.is_file():
            return p.resolve()
    raise FileNotFoundError("Set AUTOINTEGRAL_FNS_CHAIN to a complete OpenMC decay chain XML (https://openmc.org/data/#depletion-chains)")

def read_decay(path):
    result = {}
    for el in ET.parse(path).getroot().findall("nuclide"):
        name = el.attrib["name"]
        half = el.get("half_life")
        rate = math.log(2)/float(half) if half else 0.
        energy = float(el.get("decay_energy","0"))
        modes = [(d.get("target"),float(d.get("branching_ratio","1"))) for d in el.findall("decay")]
        if name in result or not math.isfinite(rate) or rate<0 or not math.isfinite(energy) or energy<0:
            raise ValueError(f"Invalid decay data for {name}")
        result[name] = (rate,energy,modes)
    if not result:
        raise ValueError("Empty depletion chain")
    return result

def source_path(root, name, code):
    m = re.fullmatch(r"([A-Z][a-z]?)([0-9]+)", name)
    if not m:
        raise ValueError(f"Unsupported initial target {name}")
    isotope = f"{m[1]}{int(m[2]):03d}"
    return root/"n"/isotope/code/"files"/f"n-{isotope}.{code}"

def za_name(za, iso=0):
    z,a = divmod(int(za),1000)
    if z<1 or z>len(ELEMENTS) or a<z:
        raise ValueError(f"Invalid residual ZA={za}")
    return ELEMENTS[z-1]+str(a)+(f"_m{iso}" if iso else "")

def za_number(n):
    m = re.fullmatch(r"([A-Z][a-z]?)([0-9]+)(?:_m[0-9]+)?",n)
    return 1000*Z[m[1]]+int(m[2])

def state_name(za, level, levels, decay, lip=False):
    base = za_name(za)
    if level==0:
        return base
    if lip:
        return za_name(za,level)
    # MF9/10 LFS is an excited-level index, not necessarily an isomer index.
    # Only accept unambiguous rank mapping over the complete evaluated set.
    known = sorted(k for k in decay if re.fullmatch(re.escape(base)+r"_m[0-9]+",k))
    ordered = sorted(levels.get(za, set())-{0})
    if len(known)!=len(ordered) or level not in ordered:
        raise ValueError(f"Cannot map residual {base} LFS={level} to decay-chain isomer; need explicit level mapping")
    return sorted(known,key=lambda x:int(x.split("_m")[1]))[ordered.index(level)]

def get_mf3(ev, mt):
    from openmc.data.endf import get_head_record,get_tab1_record
    f = StringIO(ev.section[3,mt])
    get_head_record(f)
    return get_tab1_record(f)[1]

def explicit_records(ev):
    from openmc.data.endf import get_head_record,get_tab1_record
    records, levels = {}, {}
    for mf,mt in sorted(ev.section):
        if mf not in (9,10) or mt in (18,19,20,21,38):
            continue
        f = StringIO(ev.section[mf,mt])
        count = get_head_record(f)[4]
        for _ in range(count):
            p,tab = get_tab1_record(f)
            za,level = int(p[2]),int(p[3])
            if za<=1000:
                continue
            levels.setdefault(za,set()).add(level)
            records.setdefault(mt,[]).append((mf,za,level,tab))
    return records,levels

def mf6_records(ev, mt):
    """Read product multiplicities, skip the ENDF law records (not needed here)."""
    from openmc.data.endf import get_head_record,get_tab1_record,get_tab2_record,get_list_record,get_cont_record
    f = StringIO(ev.section[6,mt])
    out=[]
    for _ in range(get_head_record(f)[4]):
        p,y = get_tab1_record(f)
        za,lip,law=int(p[0]),int(p[2]),int(p[3])
        if za>=1001:
            out.append((za,lip,y))
        if law in (0,3,4) or law<0:
            continue
        if law in (1,2,5):
            n=get_tab2_record(f)[0][5]
            for _ in range(n):
                get_list_record(f)
        elif law==6:
            get_cont_record(f)
        elif law==7:
            n=get_tab2_record(f)[0][5]
            for _ in range(n):
                m=get_tab2_record(f)[0][5]
                for _ in range(m):
                    get_tab1_record(f)
        else:
            raise ValueError(f"Unsupported MF6 LAW={law}, MT={mt}")
    return out

def fold(tabs, edges, flux):
    """Fold product of TAB1 functions, with flat lethargy within each group.
    Split at every ENDF knot, then use 4-point Gauss-Legendre on log(E).
    """
    import numpy as np
    knots = np.unique(np.concatenate([edges]+[np.asarray(t.x) for t in tabs]))
    knots = knots[(knots>=edges[0]) & (knots<=edges[-1])]
    lo,hi=knots[:-1],knots[1:]
    idx=np.searchsorted(edges,lo,side="right")-1
    keep=(idx>=0)&(idx<len(flux))&(hi>lo)
    lo,hi,idx=lo[keep],hi[keep],idx[keep]
    keep=flux[idx]>0
    lo,hi,idx=lo[keep],hi[keep],idx[keep]
    if not len(lo):
        return 0.
    # The group structure may start at zero; use flat energy for that group.
    log=edges[idx]>0
    left=np.where(log,np.log(np.maximum(lo,1e-300)),lo)
    right=np.where(log,np.log(np.maximum(hi,1e-300)),hi)
    groupwidth=np.where(log,np.log(edges[idx+1]/np.maximum(edges[idx],1e-300)),edges[idx+1]-edges[idx])
    nodes,weights=np.polynomial.legendre.leggauss(4)
    q=0.5*(right-left)[:,None]*nodes+0.5*(right+left)[:,None]
    x=q.copy()
    x[log]=np.exp(q[log])
    values=np.ones_like(x)
    for tab in tabs:
        v=np.asarray(tab(x.ravel())).reshape(x.shape)
        v[(x<tab.x[0])|(x>tab.x[-1])] = 0.
        if not np.all(np.isfinite(v)) or np.any(v < -1e-10):
            raise ValueError("Invalid activation cross section/multiplicity")
        values*=np.maximum(v,0.)
    return float(np.sum((values@weights)*0.5*(right-left)*flux[idx]/groupwidth))

def processed_eval(path,args,cache):
    from openmc.data.endf import Evaluation
    from openmc.data.njoy import make_pendf
    ev=Evaluation(str(path))
    njoy=shutil.which(args.njoybin)
    if not njoy:
        raise FileNotFoundError(f"NJOY unavailable: {args.njoybin}")
    key=hashlib.sha256((digest(path)+digest(njoy)+str(args.temperature)+"fns-pendf-1").encode()).hexdigest()
    dest=cache/(key+".pendf")
    if not dest.is_file():
        cache.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            out=Path(tmp)/"broadr"
            make_pendf(str(path),pendf=str(Path(tmp)/"pendf"),broadr=str(out),
                       temperatures=[args.temperature], njoy_exec=njoy)
            if not out.is_file() or not out.stat().st_size:
                raise ValueError("NJOY did not produce broadened PENDF")
            os.replace(out,dest)
    # BROADR PENDF is not always a complete ENDF-6 evaluation header.
    # Scan its MF3 sections directly (single material, single temperature).
    sections = {}
    with dest.open() as stream:
        for line in stream:
            try:
                mf, mt = int(line[70:72]), int(line[72:75])
            except ValueError:
                continue
            if mf==3 and mt>0:
                sections.setdefault((mf,mt),[]).append(line)
    if (3,1) not in sections:
        raise ValueError(f"NJOY PENDF lacks total cross section: {dest}")
    return ev, SimpleNamespace(section={k:"".join(v) for k,v in sections.items()})

def activation(path, target, args, edges, flux, decay, cache):
    """Spectrum averages in barn. Prefer explicit product sections; otherwise
    use exclusive channel balance. TENDL/TEFAL inclusive MT5 data are treated
    as inclusive, not added a second time to exclusive production.
    """
    ev,pe=processed_eval(path,args,cache)
    if (int(ev.target["atomic_number"])*1000+int(ev.target["mass_number"])!=za_number(target)
        or int(ev.target.get("isomeric_state",0))!=0):
        raise ValueError(f"ENDF target mismatch: {path}")
    mts={mt for mf,mt in pe.section if mf==3}
    xs={}
    def tab(mt):
        if mt not in xs:
            xs[mt]=get_mf3(pe,mt)
        return xs[mt]
    def sigma(mt):
        return fold([tab(mt)],edges,flux) if mt in mts else 0.
    # Avoid silently discarding fission product yields.
    if sigma(18)>1e-8:
        raise ValueError(f"{target}: fission contribution requires an explicit fission-yield adapter")
    records,levels=explicit_records(ev)
    products, inclusive, details, warnings = {}, {}, [], []
    def add(dest,n,v,mt,method):
        if v>0 and n!=target:
            dest[n]=dest.get(n,0.)+v
            details.append((n,mt,method,v))
    groups={103:range(600,650),104:range(650,700),105:range(700,750),
            106:range(750,800),107:range(800,850),16:range(875,892)}
    suppress={x for mt,g in groups.items() if mt in mts for x in g}
    # Explicit product sections on aggregate MTs take precedence over their
    # sublevels, which would otherwise double-count the same reaction.
    candidates=set(EMITTED)|set(records)|{5}
    for mt,g in groups.items():
        if mt not in mts:
            candidates.update(x for x in g if x in mts)
    # Capture/nonelastic resonance cross sections come from broadened PENDF.
    tefal=bool(re.search(r"TENDL|TEFAL|TALYS",ev.section.get((1,451),""),re.I))
    for mt in sorted(candidates-suppress):
        if mt in (1,2,3,18,19,20,21,38,201,202,203,204,205,206,207):
            continue
        rs=records.get(mt,[])
        if rs:
            seen=set()
            for mf,za,level,t in rs:
                if (za,level) in seen:
                    raise ValueError(f"Duplicate MF9/10 product MT={mt}, ZA={za}, LFS={level}")
                seen.add((za,level))
                if mf==9 and mt not in mts:
                    raise ValueError(f"Missing MF3 cross section for MF9 MT={mt}")
                v=fold([t] if mf==10 else [tab(mt),t],edges,flux)
                if v<=0:
                    continue
                n=state_name(za,level,levels,decay)
                add(inclusive if mt==5 and tefal else products,n,v,mt,f"MF{mf}")
            continue
        if mt==5:
            if (6,mt) in ev.section and mt in mts:
                found=False
                for za,lip,t in mf6_records(ev,mt):
                    # Exclude emitted light particles here; residuals only.
                    if za//1000<=2:
                        continue
                    v=fold([tab(mt),t],edges,flux)
                    if v>0:
                        found=True
                        add(products,state_name(za,lip,levels,decay,lip=True),v,mt,"MF6")
                if not found and sigma(mt)>0:
                    warnings.append("MT5 has no usable heavy product yield")
            elif sigma(mt)>0:
                warnings.append("MT5 has no explicit residual production data")
            continue
        # Explicit isomer excitation data (MT4) only, no generic inelastic loss.
        if mt not in mts:
            continue
        mapped=mt if mt in EMITTED else next((k for k,g in groups.items() if mt in g),None)
        if mapped is None:
            continue
        v=sigma(mt)
        if v<=0:
            continue
        dz,da=EMITTED[mapped]
        residual=za_number(target)+1-1000*dz-da
        n=za_name(residual)
        if (6,mt) in ev.section:
            matching=[(za,lip,t) for za,lip,t in mf6_records(ev,mt) if za==residual]
            if matching:
                for za,lip,t in matching:
                    v=fold([tab(mt),t],edges,flux)
                    if v>0:
                        add(products,state_name(za,lip,levels,decay,lip=True),v,mt,"MF6")
                continue
        if any(re.fullmatch(re.escape(n)+r"_m[0-9]+",k) for k in decay):
            warnings.append(f"MT{mt} {n}: no evaluated isomer branch, assigned ground state")
        add(products,n,v,mt,"MF3 ground-state balance")
    if inclusive:
        # TEFAL MT5/MF10 may include exclusive contributions. Keep the larger
        # inclusive or exclusive folded yield per residual, not their sum.
        for n,v in inclusive.items():
            products[n]=max(products.get(n,0.),v)
        warnings.append("TENDL/TEFAL MF10 MT5 inclusive: max(inclusive, exclusive) per folded residual; review when differences important")
    if not products:
        raise ValueError(f"No supported positive activation cross sections in {path}")
    if 3 in mts:
        # Nonelastic includes non-transmuting inelastic scattering. A product
        # sum above nonelastic is a strong indicator of double counting.
        nonelastic=sigma(3)
        if sum(products.values())>1.05*nonelastic and sum(products.values())-nonelastic>1e-8:
            raise ValueError(f"{target}: folded product sum exceeds nonelastic cross section; review inclusive/aggregate overlap")
    import numpy as np
    if 1 not in mts:
        raise ValueError(f"No total cross section in processed evaluation {target}")
    total_tab=tab(1)
    # Check entire active groups against the data domain, allowing partial
    # edge groups (typical CCFE group boundaries rarely coincide with Emax).
    outside=(edges[:-1]>=total_tab.x[-1]) | (edges[1:]<=total_tab.x[0])
    if float(np.sum(flux[outside])) > 1e-6:
        raise ValueError(f"{target}: more than 1e-6 of source flux lies outside ENDF energy range")
    total=sigma(1)
    if total<=0:
        raise ValueError(f"No total cross section for thin-activation check: {path}")
    if sum(products.values())>total*1.05:
        raise ValueError(f"Product cross section sum exceeds total for {target}; possible double counting")
    return products,total,details,warnings

def solve_network(atoms, transitions, decay, irradiation, times, total_flux, max_probability,
                  solver=None):
    """Atom-count inventory, with exact constant-flux and cooling intervals."""
    import numpy as np
    from scipy.sparse import lil_matrix
    if solver is None:
        from openmc.deplete.cram import CRAM48
        solver=CRAM48
    if max_probability>1e-3:
        raise ValueError(f"Initial target collision probability {max_probability:g} exceeds first-order limit 1e-3")
    names=set(atoms)|{n for p in transitions.values() for n in p}
    queue=list(names)
    while queue:
        n=queue.pop()
        if n not in decay:
            raise ValueError(f"Decay chain missing {n}")
        rate,energy,modes=decay[n]
        if rate and not 0.99<=sum(b for _,b in modes)<=1.01:
            raise ValueError(f"Decay branching ratios incomplete for {n}")
        for child,b in modes:
            if b<0 or not math.isfinite(b):
                raise ValueError(f"Invalid decay branching for {n}")
            if child and child.lower()!="nothing" and b>0 and child not in names:
                names.add(child)
                queue.append(child)
    order=sorted(names)
    index={n:i for i,n in enumerate(order)}
    a=lil_matrix((len(order),len(order)),dtype=float)
    heat=np.zeros(len(order))
    for n,i in index.items():
        rate,energy,modes=decay[n]
        a[i,i]-=rate
        heat[i]=rate*energy*EV_TO_MICROW
        for child,b in modes:
            if child in index:
                a[index[child],i]+=rate*b
    r=a.copy()
    for parent,channels in transitions.items():
        j=index[parent]
        for n,xs in channels.items():
            rate=xs*total_flux*1e-24
            r[j,j]-=rate
            r[index[n],j]+=rate
    n0=np.array([atoms.get(n,0.) for n in order])
    n=solver(r.tocsc(),n0,irradiation)
    previous=0.
    result=[]
    for time in times:
        n=solver(a.tocsc(),n,time-previous)
        if not np.all(np.isfinite(n)) or np.min(n)<-max(1.,np.max(n)*1e-12):
            raise ValueError("Invalid depletion inventory")
        result.append(float(heat@np.maximum(n,0.)))
        previous=time
    return result

def plot_decay_heat(outdir, case_name, times, measured, calculations):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(8,5))
    ax.errorbar(times,[r[1] for r in measured],yerr=[r[2] for r in measured],fmt="ko",ms=3,label="Experiment")
    for label,cal in calculations.items():
        ax.plot(times,cal,label=label,**library_line_style(label))
    ax.set(xscale="log",yscale="log",xlabel="Cooling time (s)",ylabel="Decay heat (µW/g)",title=case_name)
    ax.legend()
    fig.tight_layout()
    fig.savefig(outdir/"decay_heat.png",dpi=160)
    plt.close(fig)


def execute(args, case, outdir):
    import numpy as np
    import openmc
    from openmc.mgxs import GROUP_STRUCTURES
    outdir.mkdir(parents=True,exist_ok=True)
    manifest_path = case.deck.parent.parents[1] / "conderc_manifest.json"
    if manifest_path.is_file():
        source_manifest=json.loads(manifest_path.read_text())
        source_record=next(r for r in source_manifest["cases"] if r["case"]==case.name)
        repo=manifest_path.parents[3]
        for item in source_record["files"]:
            p=repo / item["path"]
            if not p.is_file() or digest(p)!=item["sha256"]:
                raise ValueError(f"FNS source missing or changed since installation: {p}")
    mass,comp,total_flux,irr,cooling=read_deck(case.deck)
    atoms=initial_atoms(comp,mass)
    if args.nuclide not in atoms:
        return {"status":"NOT_APPLICABLE","detail":"Isotope not in natural sample"}
    unit,measured=read_experiment(case.experiment,cooling)
    times=[x[0] for x in measured]
    edges=np.asarray(GROUP_STRUCTURES["CCFE-709"])
    flux=np.asarray(read_flux(case.spectrum)[::-1])
    flux/=flux.sum()
    if len(edges)!=710 or not np.all(np.diff(edges)>0):
        raise ValueError("Unexpected OpenMC CCFE-709 group structure")
    chain=chain_path(args)
    decay=read_decay(chain)
    cache=(args.cache_dir or args.outdir/"cache")/"fns-pendf"
    fixed={}
    baseline=args.fns_baseline
    for n in atoms:
        if n==args.nuclide:
            continue
        path=args.baseline_files.get(n,source_path(args.libraries,n,baseline))
        if not path.is_file():
            raise FileNotFoundError(f"Missing fixed sample evaluation: {path}")
        fixed[n]=path
    manifest={"case":case.name,"target":args.nuclide,"openmc_version":openmc.__version__,
              "method":"OpenMC CRAM48; initial-sample activation and complete decay closure",
              "approximation":"secondary activation omitted; max initial total collision probability limited to 1e-3; no fission yields",
              "spectrum":"CCFE-709 descending reversed, normalized to deck flux; flat lethargy within group",
              "mass_g":mass,"flux_n_cm2_s":total_flux,"irradiation_s":float(irr),
              "measurement_time_unit":unit,"heat_units":"microW/g",
              "initial_atoms":atoms,"chain":str(chain),"chain_sha256":digest(chain),
              "sources":{str(p):digest(p) for p in (case.deck,case.spectrum,case.experiment)},
              "fixed":{n:{"file":str(p),"sha256":digest(p)} for n,p in fixed.items()},
              "runs":{},"failed":{},"missing":{}}
    fixed_data={n:activation(p,n,args,edges,flux,decay,cache) for n,p in fixed.items()}
    calculations={}
    labels=LABELS[:1] if args.stage=="test" else LABELS
    for label,code in labels:
        source=args.file if code is None else source_path(args.libraries,args.nuclide,code)
        if source is None or not source.is_file():
            manifest["missing"][label]=str(source)
            continue
        try:
            data={**fixed_data,args.nuclide:activation(source,args.nuclide,args,edges,flux,decay,cache)}
            probability=max(info[1] for info in data.values())*total_flux*float(irr)*1e-24
            heat=solve_network(atoms,{n:info[0] for n,info in data.items()},decay,float(irr),
                               times,total_flux,probability)
            calculations[label]=[x/mass for x in heat]
            manifest["runs"][label]={"file":str(source),"sha256":digest(source),
                   "max_initial_total_collision_probability":probability,
                   "folded_activation_barns":{n:v[0] for n,v in data.items()},
                   "warnings":{n:v[3] for n,v in data.items() if v[3]},
                   "product_records":{n:v[2] for n,v in data.items()}}
        except Exception as exc:
            manifest["failed"][label]=str(exc)
            print(f"AUTOINTEGRAL FNS {case.name} {label}: {exc}",flush=True)
    dump(outdir/"manifest.json",manifest)
    if not calculations or (args.file and "NEW" not in calculations):
        raise ValueError(f"No NEW FNS decay heat result; see {outdir/'manifest.json'}")
    with (outdir/"decay_heat_comparison.csv").open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(("evaluation","cooling_time_s","C_microW_g","E_microW_g","E_unc_microW_g","C_over_E"))
        for label,cal in calculations.items():
            for (t,e,u),c in zip(measured,cal):
                writer.writerow((label,t,c,e,u,c/e if e>0 else ""))
    plot_decay_heat(outdir, case.name, times, measured, calculations)
    for label,run in manifest["runs"].items():
        if run["warnings"]:
            print(f"AUTOINTEGRAL FNS {case.name} {label}: activation warnings; see manifest.json",flush=True)
    status="PARTIAL" if (manifest["failed"] or manifest["missing"] or
                          any(run["warnings"] for run in manifest["runs"].values())) else "COMPLETED"
    return {"status":status,"detail":f"{len(calculations)} evaluations; see manifest; first-order activation"}
