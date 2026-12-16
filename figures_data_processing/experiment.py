"""One experiment as a value: its name, stamp and store, passed explicitly in
place of the module globals panels.EXP_NUM / EXP_NAME."""
import dataclasses
import json
import os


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
        """A scenario's seed names in folder order, as explore._seed_names: from
        the store's exports when they hold any, else listed under 04_Output."""
        import explore
        names = explore._store_seeds(self.store, scenario)
        if names:
            return names
        import simplicity.dir_manager as dm
        from _scenarios import one_sod
        sod = one_sod(self.name, scenario, self.stamp)
        if sod is None:
            raise FileNotFoundError(f"{scenario} has no simulation output here and no seeds in the store")
        return [os.path.basename(d) for d in dm.get_seeded_simulation_output_dirs(sod)]
