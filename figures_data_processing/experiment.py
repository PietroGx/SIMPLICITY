"""One experiment as a value: its name, stamp and store. panels and explore take
it as an argument, resolved once per request by Experiment.of(store)."""
import dataclasses
import json
import os
import threading


OLD_K_D_RULE = "linear-search-v0"

@dataclasses.dataclass(frozen=True)
class Experiment:
    name: str
    stamp: str
    store: str

    @classmethod
    def of(cls, store):
        """From `<store>/experiment.json` ({name, stamp}) if present, else from
        the directory `<name>_<stamp>` the store sits in (or is)."""
        f = os.path.join(store, "experiment.json")
        if os.path.isfile(f):
            with open(f) as fh:
                j = json.load(fh)
            return cls(str(j["name"]), str(j["stamp"]), store)
        import layout
        tag = os.path.basename(layout.root_of(store))
        name, sep, stamp = tag.rpartition("_")
        if not (sep and name and stamp):
            raise ValueError(f"{store}: no experiment.json and {tag!r} is not <name>_<stamp>")
        return cls(name, stamp, store)

    def ssod(self, scenario, seed):
        """The simulation output directory of one scenario and seed name, or None."""
        import compute
        return compute.ssod_for(scenario, seed, self.stamp, self.name)

    def seeds(self, scenario):
        """A scenario's seed names in folder order (explore._seed_names)."""
        import explore
        return list(explore._seed_names(self, scenario))

    def k_d_rule(self):
        """The rule that made this experiment's k_d, from each simulation's
        `k_d.json`: its `k_d_rule`, "linear-search-v0" when no simulation has
        the file (runs before v2.7.22), None when the raw output is not here.
        Raises when the simulations disagree."""
        import panels
        rules, seen = set(), 0
        for scen in panels.SCEN_ORDER:
            try:
                names = self.seeds(scen)
            except Exception:
                continue
            for seed in names:
                try:
                    d = self.ssod(scen, seed)
                except Exception:
                    d = None
                if not d or not os.path.isdir(d):
                    continue
                seen += 1
                f = os.path.join(d, "k_d.json")
                if os.path.isfile(f):
                    with open(f) as fh:
                        rules.add(str(json.load(fh)["k_d_rule"]))
                else:
                    rules.add(OLD_K_D_RULE)
        if len(rules) > 1:
            raise ValueError(f"{self.name} #{self.stamp}: simulations made under several k_d rules: {sorted(rules)}")
        return rules.pop() if seen else None

    def write(self):
        """Record name, stamp and `k_d_rule` in `<store>/experiment.json`;
        refuses to change a name, stamp or rule already there."""
        f = os.path.join(self.store, "experiment.json")
        j = {}
        if os.path.isfile(f):
            with open(f) as fh:
                j = json.load(fh)
            if (str(j.get("name")), str(j.get("stamp"))) != (self.name, self.stamp):
                raise ValueError(f"{f} names {j.get('name')} #{j.get('stamp')}, not {self.name} #{self.stamp}")
        rule = self.k_d_rule()
        if j.get("k_d_rule") and rule and j["k_d_rule"] != rule:
            raise ValueError(f"{f} says k_d rule {j['k_d_rule']}, the simulations say {rule}")
        new = dict(name=self.name, stamp=self.stamp, k_d_rule=j.get("k_d_rule") or rule)
        if new == j:
            return f
        os.makedirs(self.store, exist_ok=True)
        tmp = f"{f}.{os.getpid()}.{threading.get_ident()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(new, fh)
        os.replace(tmp, f)
        return f
