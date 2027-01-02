"""Two distinct continuations, triggered before and after joint selection."""
from collections import Counter

import extend
import retune
import review
import review_reception as checks
from fresh_inputs import data, need, save, starts


def run(args, out, prior, local):
    screen = data(prior, "screen")
    stage = args.stage
    old = starts(screen, stage)
    first = 0 if args.first is None else args.first
    stop = len(old) if args.stop is None else args.stop
    need(0 <= first < stop <= len(old), "interval in ordered settings and draws")
    metrics = []
    contacts = []
    targets = checks.screened(screen/"selected") if stage == "destination" else None
    if targets is not None:
        need(len(old) == len(targets), "all branch and perturbation failures")
    for i in range(first, stop, 40):
        group = []
        for j in range(i, min(stop, i+40)):
            old_row = old[j]
            if stage == "additional":
                row = extend.solve(old_row)
                check = review.paired(old_row, row, second=True)
            else:
                row = retune.solve(old_row)
                check, contacts_here = checks.verify_pair(j, old_row, row, targets[j], True)
                contacts.extend(contacts_here)
            group.append(row)
            metrics.append(check)
        save(out, f"solutions-{i:05d}.json", group)
    save(out, "pairs.csv", checks.csv_text(metrics))
    if targets is not None:
        save(out, "contacts.csv", checks.csv_text(contacts, checks.NAMES))
        fields = ("after_clear", "starts", "steps", "trials", "cap", "extra")
        gain = "change_utility"
    else:
        fields = ("passed", "kept", "restarts", "models", "trials", "trust_steps", "trust_trials")
        gain = "utility_change"
    return dict(first=first, stop=stop, population=len(old), pairs=len(metrics),
                work={name: int(sum(r[name] for r in metrics)) for name in fields},
                changed=sum(int(r[gain] > 1.e-7) for r in metrics),
                choices=dict(Counter(a["chosen"] for a in metrics)))
