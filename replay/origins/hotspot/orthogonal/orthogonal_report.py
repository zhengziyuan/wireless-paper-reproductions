"""Read physical witnesses and derive the paired tables, without optimizing."""
from pathlib import Path
import csv
import io
import json
from collections import Counter
import numpy as np

from run_orthogonal import (shared, original, record, METHODS, HERE, PARENT,
                            unpack, need, STARTS, DRAWS)
from metrics_null import BLOCK, BLOCKS, characterization, seed


def table(rows):
    buf = io.StringIO(newline="")
    w = csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator="\n")
    w.writeheader()
    for row in rows:
        w.writerow({k:format(v,".12g") if isinstance(v,(float,np.floating)) else v
                    for k,v in row.items()})
    return buf.getvalue()


def statistics(designs, candidates=METHODS):
    """Only fixed-statistics objectives participate in selection."""
    return max(candidates,key=lambda name:designs[name]["score"])


def summary(scores):
    x = np.asarray(scores)
    return dict(mean=float(x.mean()), se=float(x.std(ddof=1)/np.sqrt(len(x))),
                wins=int(np.sum(x>1e-8)), losses=int(np.sum(x< -1e-8)))


def verify_state(z,metric,draws,gate,state):
    phase = unpack(state["phase"])
    W = unpack(state["W"])
    k = len(z["nhu_mean"])
    need(phase.shape==(25,) and W.shape==(16,16), "selected dimensions")
    need(max(abs(abs(phase)-1))<1e-10 and abs(np.linalg.norm(W)**2-100.)<1e-7, "100 W")
    value,sinr = shared.physical(z,phase,W)
    need(np.max(abs(np.array(state["sinr"])-sinr))<1e-9 and
         abs(value-state["score"])<1e-8 and np.min(sinr[:k])>=gate["target"]-1e-8,
         "protected transmission")
    trials = state["trials"]
    need([t["seed"] for t in trials]==list(range(STARTS)), "start ordering")
    for trial in trials:
        need(trial["power_error"]<1e-7 and trial["protection_margin"]>=-1e-8,
             "feasible candidates")
        need(trial["stopped"]==(trial["active_gap"]<=1e-5 and trial["phase_norm"]<=1e-6),
             "termination")
    pick = max(trials,key=lambda t:t["score"])
    need(state["index"]==pick["seed"] and state["score"]==pick["score"], "winner")
    seedphase = shared.start_state(16-k,pick["seed"])[0]
    first = shared.stage(z,metric)
    start = first(seedphase)[0]
    end,grad = first(phase)
    scale = max(1.,abs(start))
    need(end>=start-1e-8*scale and
         abs(np.linalg.norm(grad)/scale-pick["phase_norm"])<1e-8, "phase witness")
    # Direct construction in place of channel.combine for this check.
    H,G,R,_ = draws
    effective = H.copy()
    effective[:,k:] += (R*phase)@G
    gains = abs(effective@W)**2
    wanted = np.diagonal(gains,axis1=1,axis2=2).copy()
    j = np.arange(16)
    gains[:,j,j] = 0.
    ratios = wanted/(1.+gains.sum(axis=2))
    rates = np.log1p(ratios)/np.log(2.)
    net = rates[:,k:].sum(axis=1)
    mc = state["mc"]
    need(len(net)==DRAWS and max(abs(net-mc["samples"]))<1e-8 and
         max(abs(rates.mean(axis=0)-mc["users"]))<1e-9 and
         max(abs((ratios[:,:k]<gate["target"]).mean(axis=0)-mc["outage"]))<1e-12,
         "common draws")
    need(abs(net.mean()-mc["mean"])<1e-9 and
         abs(net.std(ddof=1)/np.sqrt(DRAWS)-mc["se"])<1e-9,"physical log rates")
    return dict(objective=end, raw_norm=float(np.linalg.norm(grad)), scale=scale)


def combined(index,root=HERE,parent=PARENT):
    a = record(index,root)
    b = original(index,parent)
    for k in ("profile","db","U","target","starts"):
        need(a[k]==b[k],"same law and threshold")
    need(a["starts"]==STARTS and a["index"]==index,"case index")
    models = dict(legacy=b["designs"]["TwoStage"], **a["designs"])
    need(tuple(models)==METHODS, "method list")
    return a, models


def verify_case(index,case,states,entry):
    label,db,u,gate = entry
    need((label,db,u,gate["target"])==(case["profile"],case["db"],case["U"],case["target"]),
         "admitted setting")
    cfg = shared.config(db,u)
    z = shared.model(cfg)
    probes = case["diagnostics"]["training"]
    need(probes["draws"]==BLOCKS*BLOCK and probes["auxiliary_seed"]==seed(db,u),"training details")
    need(max(probes[v] for v in ("svd_error","null_error","idempotence_error"))<1e-9,"null checks")
    cov = shared.fields(z,np.ones(25))[:16-u]
    traces = np.trace(cov,axis1=1,axis2=2).real
    nuisance = np.einsum("i,ijk->jk",1./traces,cov)
    metrics = {k:unpack(v) for k,v in case["metrics"].items()}
    for name,t in metrics.items():
        spectra = case["diagnostics"]["spectra"][name]
        need(all(abs(spectra[k]-v)<1e-8 for k,v in characterization(t,nuisance).items()),
             "reported metric spectrum")
    base = shared.projector(z)
    need(np.linalg.norm(metrics["legacy"]-base)<1e-9,"legacy integrals")
    q = metrics["orthogonal"]
    need(abs(np.trace(q)-u)<1e-9 and np.linalg.eigvalsh(q)[-1]<=1.+1e-10,"mean projection")
    need(np.linalg.norm(metrics["balanced"]-q*np.trace(base)/u)<1e-8,"legacy trace")
    R = np.eye(16) + np.einsum("i,ijk->jk",gate["powers"],cov)
    need(np.linalg.norm(R@metrics["whitened"]-np.eye(16))<1e-8,"price weighting")
    draws = shared.link(cfg,0,DRAWS)
    return {name:verify_state(z,t,draws,gate,states[name]) for name,t in metrics.items()}

def output_rows(case,states,witnesses):
    rows = []
    ref = states["legacy"]
    panel = {k:case[k] for k in ("index","profile","db","U","target")}
    for name,z in states.items():
        paired = summary(np.subtract(z["mc"]["samples"],ref["mc"]["samples"]))
        trial = z["trials"]
        matched = summary([x["score"]-y["score"] for x,y in zip(trial,ref["trials"],strict=True)])
        win = trial[z["index"]]
        params = case["diagnostics"]["spectra"][name]
        scores = sorted((x["score"] for x in trial),reverse=True)
        rows.append(dict(**panel, metric=name, seed=z["index"], score=z["score"],
            runner_up_gap=scores[0]-scores[1], within_one_microbit=sum(v>=scores[0]-1e-6 for v in scores),
            stat_delta=z["score"]-ref["score"], mc=z["mc"]["mean"], se=z["mc"]["se"],
            mc_delta=paired["mean"], paired_se=paired["se"], wins=paired["wins"],
            losses=paired["losses"], stopped=sum(t["stopped"] for t in trial),
            selected_stopped=int(win["stopped"]), active_gap=win["active_gap"], phase_norm=win["phase_norm"],
            phase_steps=sum(t["phase_steps"] for t in trial), active_steps=sum(t["active_steps"] for t in trial),
            start_mean_delta=matched["mean"], start_wins=matched["wins"], start_losses=matched["losses"],
            worst_outage=max(z["mc"]["outage"]), average_outage=float(np.mean(z["mc"]["outage"])),
            min_margin=min(t["protection_margin"] for t in trial),
            **params, **witnesses[name]))
    name = statistics(states)
    selected = next(row for row in rows if row["metric"]==name)
    choice = {k:selected[k] for k in ("metric","seed","score","stat_delta","mc","se","mc_delta","paired_se")}
    return rows,dict(**panel,**choice),dict(**panel,**case["diagnostics"]["training"])


def group(rows):
    counts = Counter(r["metric"] for r in rows)
    def descriptive(label):
        return {k:float(v([r[label] for r in rows]))
                for k,v in (("minimum",min),("median",np.median),("maximum",max),("mean",np.mean))}
    scores = np.array([r["stat_delta"] for r in rows])
    actual = np.array([r["mc_delta"] for r in rows])
    se = np.array([r["paired_se"] for r in rows])
    return dict(counts=dict(counts), stat=descriptive("stat_delta"), log=descriptive("mc_delta"),
       statistical_wins=int(np.sum(scores>1e-8)), statistical_losses=int(np.sum(scores< -1e-8)),
       log_wins=int(np.sum(actual>1e-8)), log_losses=int(np.sum(actual< -1e-8)),
       above_two_se=int(np.sum(actual>2*se+1e-8)), below_two_se=int(np.sum(actual< -2*se-1e-8)))


def evaluate(root=HERE,parent=PARENT):
    rates, winners, diagnostics = [], [], []
    cases = shared.inputs(parent)
    need(len(cases)==19,"19 targets")
    for i,entry in enumerate(cases):
        case,states = combined(i,root,parent)
        witness = verify_case(i,case,states,entry)
        r,w,t = output_rows(case,states,witness)
        rates.extend(r)
        winners.append(w)
        diagnostics.append(t)
    # The final requested profile uses the same test and auxiliary
    # channels as the last common profile. Count that bank only once.
    need(all(diagnostics[-1][k]==diagnostics[-2][k]
             for k in diagnostics[-1] if k not in ("index","profile","target")), "shared bank")
    primary = [r for r in rates if r["profile"]=="common"]
    info = dict(designs=len(rates), starts=len(rates)*STARTS,
                stopped=sum(r["stopped"] for r in rates),
                selected_stopped=sum(r["selected_stopped"] for r in rates),
                holdout_checks=len(rates)*DRAWS,
                unique_training_draws=sum(d["draws"] for d in diagnostics[:-1]),
                amplified=sum(d["amplified"] for d in diagnostics[:-1]),
                method={name:group([r for r in primary if r["metric"]==name]) for name in METHODS[1:]},
                combined=group(winners[:-1]))
    return rates,winners,diagnostics,info


def reports(root=HERE,parent=PARENT):
    rates,winners,diagnostics,info = evaluate(root,parent)
    return {"rates":table(rates), "selection":table(winners),
            "training":table(diagnostics)},info


def verify_tables(output,root=HERE):
    for name,text in output.items():
        values = list(csv.DictReader(io.StringIO(text)))
        stored = (root/f"{name}.csv").read_text("utf8")
        rows = list(csv.DictReader(io.StringIO(stored)))
        for x,y in zip(values,rows,strict=True):
            need(x.keys()==y.keys(), "columns in "+name)
            for key,u in x.items():
                v = y[key]
                if u==v:continue
                # The independently reconstructed derivatives may round
                # differently across CPUs. Other fields are saved inputs.
                need(key in ("objective","raw_norm","scale","min_margin") and
                     np.isclose(float(u),float(v),rtol=1.e-9,atol=1.e-8),
                     "numeric replay "+name+" "+key)


if __name__=="__main__":
    output,results = reports()
    verify_tables(output)
    print(json.dumps(results,indent=2,ensure_ascii=False))
