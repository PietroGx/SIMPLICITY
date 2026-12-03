#!/usr/bin/env python3
"""The settings tool's warnings and timeline projection
(scripts/experiment_settings_gui/server.py derive()).

    python tests/test_settings_tool_warnings.py

No simulation runs. The reference parameters and genome are copied to a scratch
directory named test_settings_tool_warnings_*, removed at exit.
"""
import atexit
import json
import os
import shutil
import sys
import tempfile

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
sys.path[:0] = [REPO, os.path.join(REPO, 'scripts', 'experiment_settings_gui')]

import simplicity                                                 # noqa: E402
assert simplicity.__file__.startswith(os.path.join(REPO, 'simplicity')), simplicity.__file__
import simplicity.dir_manager as dm                               # noqa: E402

SCRATCH = tempfile.mkdtemp(prefix='test_settings_tool_warnings_')
shutil.copytree(os.path.join(dm.get_data_dir(), '00_Reference_parameters'),
                os.path.join(SCRATCH, 'Data', '00_Reference_parameters'))
shutil.copy(os.path.join(dm.get_data_dir(), 'reference.txt'), os.path.join(SCRATCH, 'Data'))  # else fetched
dm.set_data_dir(os.path.join(SCRATCH, 'Data'))
atexit.register(shutil.rmtree, SCRATCH, True)

import server                                                     # noqa: E402
import experiment_settings as es                                  # noqa: E402

fails = []
R_WORDS = ('differs from population R', 'thresholds differ', 'no longer equal',
           'transmit at', 'never in effect')


def check(label, got, want):
    ok = got == want
    if not ok:
        fails.append(label)
    print(f"  {'ok  ' if ok else 'FAIL'} {label:66s} got={got!r}")


def load(name):
    with open(os.path.join(es.SETTINGS_DIR, name)) as fh:
        return es.with_defaults(json.load(fh))


def r_warnings(s):
    res = server.check(s)
    assert not res['errors'], res['errors']
    return [w for w in res['derived']['warnings'] if any(k in w for k in R_WORDS)]


def switched(onset_at_switch=True, day=0.0, R_long=1.05, lsw=None, Rl2=None):
    """The default file with R 1.5 -> 1.05 at 9000 and one long-shedder scenario."""
    s = load(os.path.basename(es.DEFAULT_SETTINGS))
    s['population'].update(R=1.5, R_after_switch=1.05, R_switch_threshold=9000)
    x = s['scenarios'][1]
    x.update(R_long=R_long, long_shedder_onset=day, long_shedder_onset_at_switch=onset_at_switch,
             R_long_switch_threshold=lsw, R_long_after_switch=Rl2)
    s['scenarios'] = s['scenarios'][:2]
    return s


def user_case():
    """Test_R_switch.json's layout with R_long equal to R_after_switch, fixed here:
    the file itself is the user's and changes."""
    s = load('Test_R_switch.json')
    for x in s['scenarios']:
        if x['long_shedders_ratio'] > 0:
            x.update(R_long=s['population']['R_after_switch'], long_shedder_onset=0.0,
                     long_shedder_onset_at_switch=True, R_long_after_switch=None,
                     R_long_switch_threshold=None)
    return s


def test_user_file():
    s = user_case()
    check('onset at the switch, R_long = R_after_switch: no R-mismatch warning', r_warnings(s), [])
    s['scenarios'][1]['R_long'] = s['population']['R_after_switch'] + 0.05
    check('  and R_long off by 0.05 is flagged', len(r_warnings(s)), 1)
    s = load('Test_R_switch.json')
    res = server.check(s)['derived']
    check('one path per warning', len(res['warning_paths']), len(res['warnings']))


def test_default_file_unchanged():
    check('default file: no warnings', server.check(load(os.path.basename(es.DEFAULT_SETTINGS)))
          ['derived']['warnings'], [])


def test_onset_at_switch():
    check('toggle on, R_long = R_after_switch: nothing', r_warnings(switched()), [])
    w = r_warnings(switched(R_long=1.5))
    check('toggle on, R_long = R (pre-switch) is the mismatch', len(w), 1)
    check('  names R_long 1.5 against R_after_switch 1.05',
          'R_long 1.5 and standard hosts at R_after_switch 1.05' in w[0], True)
    check('toggle on, later R_long switch to an equal value: nothing',
          r_warnings(switched(lsw=12000, Rl2=1.05)), [])
    w = r_warnings(switched(lsw=12000, Rl2=0.9))
    check('toggle on, later R_long switch to 0.9: the stretch after it', len(w), 1)
    check('  from 12000 on', 'from 12000 cumulative infections' in w[0], True)
    w = r_warnings(switched(R_long=2.0, lsw=5000, Rl2=1.05))
    check('toggle on, R_long switch before the onset: R_long never in effect only',
          [('never in effect' in x) for x in w], [True])
    w = r_warnings(switched(R_long=1.05, lsw=5000, Rl2=0.9))
    check('  and R_long_after_switch 0.9 compared with R_after_switch',
          sorted('R_long_after_switch 0.9 and standard hosts at R_after_switch 1.05' in x for x in w),
          [False, True])


def test_day_onset():
    w = r_warnings(switched(onset_at_switch=False, day=200.0))
    check('day onset, equal after the switch: one conditional warning', len(w), 1)
    check('  says the file cannot tell', 'cannot say' in w[0] and 'below 9000' in w[0], True)
    s = switched(onset_at_switch=False, day=200.0, R_long=1.5)
    w = r_warnings(s)
    check('day onset, R_long = R: the after-switch stretch is certain', len(w), 1)
    check('  once cumulative infections reach 9000',
          'once cumulative infections reach 9000' in w[0], True)
    s['population'].update(R_after_switch=None, R_switch_threshold=None)
    w = r_warnings(s)
    check('day onset, no switch, R_long = R: nothing', w, [])
    s['scenarios'][1]['R_long'] = 1.2
    w = r_warnings(s)
    check('day onset, no switch, R_long 1.2: one', len(w), 1)


def test_no_onset_as_before():
    w = r_warnings(switched(onset_at_switch=False))
    check('no onset: R_long differs, thresholds differ, unequal after',
          [any(k in x for k in ('differs from population R', 'thresholds differ', 'no longer equal'))
           for x in w], [True, True])
    check('  exactly the old two', sorted(x.split(': ', 1)[1][:9] for x in w),
          ['R_long 1.', 'R_long sw'])


def test_projection():
    sp = server.sm.read_standard_parameters_values()
    pop = dict(population_size=1000, infected_individuals_at_start=20, R=1.5, final_time=200,
               R_after_switch=1.05, R_switch_threshold=300)
    r = server.project(pop, server.CONTROL, sp)
    # 9 local seeds of this population (v2.6.12): switch on day 32.7-64.5, mean 43.7
    check('projected switch day near the 9-seed mean of 43.7', 40 < r['switch_day'] < 47, True)
    check('cumulative infections rise', all(b >= a for a, b in zip(r['c'], r['c'][1:])), True)
    s = switched()
    s['population']['R_switch_threshold'] = 10 ** 9
    res = server.check(s)['derived']
    check('a threshold never reached is reported',
          any('do not reach R_switch_threshold' in w for w in res['warnings']), True)
    check('  and the toggle scenario has no onset day',
          res['timeline']['scenarios'][1]['onset_day'], None)
    tl = server.check(user_case())['derived']['timeline']
    check('Test_R_switch.json: onset at the switch day',
          all(x['onset_day'] == tl['standard']['switch_day'] for x in tl['scenarios'][1:]), True)


if __name__ == '__main__':
    print('-- the user\'s file --');               test_user_file()
    print('-- default file --');                   test_default_file_unchanged()
    print('-- onset at the R switch --');          test_onset_at_switch()
    print('-- onset on a day --');                 test_day_onset()
    print('-- no onset --');                       test_no_onset_as_before()
    print('-- projection --');                     test_projection()
    print('\nSETTINGS TOOL WARNINGS PASSED' if not fails else f'\nFAILED: {fails}')
    raise SystemExit(1 if fails else 0)
