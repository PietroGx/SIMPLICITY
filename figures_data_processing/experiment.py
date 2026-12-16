"""One experiment as a value: its name, stamp and store. panels and explore take
it as an argument, resolved once per request by Experiment.of(store)."""
import dataclasses
import json
import os
import threading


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

    def write(self):
        """Record name and stamp in `<store>/experiment.json`; refuses to change one already there."""
        f = os.path.join(self.store, "experiment.json")
        if os.path.isfile(f):
            with open(f) as fh:
                j = json.load(fh)
            if (str(j.get("name")), str(j.get("stamp"))) != (self.name, self.stamp):
                raise ValueError(f"{f} names {j.get('name')} #{j.get('stamp')}, not {self.name} #{self.stamp}")
            return f
        os.makedirs(self.store, exist_ok=True)
        tmp = f"{f}.{os.getpid()}.{threading.get_ident()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(dict(name=self.name, stamp=self.stamp), fh)
        os.replace(tmp, f)
        return f
