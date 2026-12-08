"""Sampler tests on the flow beta2 0.95 run, epoch 100 (sampler_tests_beta2.sh): stochastic bridge
(remask1) and 128 ODE steps vs the default deterministic 32-step ODE, on val and train regions,
paired over regions; and each sampler's train - val gap, next to the masked recipe's."""
exec(open("/scratch/users/diamant/smfnet_figwig/recipe/summarize_fiber.py").read().split('print(f"observed')[0])
RUN = "recipe_floor85_100ep_flow_beta2_095"
for split in ("val", "train"):
    obs = load("2kb", split, 99).run_length_zeros_mean_observed.median()
    print(f"=== {split} (observed accessible run mean {obs:.3f}): median, (paired vs the 32-step ODE)")
    base = load(RUN, split, 99)
    for tag in ("", "_remask1", "_steps128"):
        t = load(RUN, split, f"99{tag}")
        if t is None:
            continue
        print(f"  {tag[1:] or 'ode32':9s} " + "  ".join(
            f"{n} {t[c].median():.4f} ({paired(t, base, c)})" for n, c in C.items()))
    m = load("recipe_floor85_100ep", split, 99)
    print(f"  {'masked':9s} " + "  ".join(f"{n} {m[c].median():.4f} ({paired(m, base, c)})" for n, c in C.items()))
print("=== train - val, difference of medians")
for tag in ("", "_remask1", "_steps128"):
    a, b = load(RUN, "train", f"99{tag}"), load(RUN, "val", f"99{tag}")
    if a is not None and b is not None:
        print(f"  {tag[1:] or 'ode32':9s} " + "  ".join(f"{n} {a[c].median() - b[c].median():+.4f}" for n, c in C.items()))
a, b = load("recipe_floor85_100ep", "train", 99), load("recipe_floor85_100ep", "val", 99)
print(f"  {'masked':9s} " + "  ".join(f"{n} {a[c].median() - b[c].median():+.4f}" for n, c in C.items()))
