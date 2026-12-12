"""Evaluate steps with a local rate of 73 and an outer rate of 67."""
from likelihood import dump, load_samples
from smooth_ladder import step_fit
from scipy.optimize import brentq


def main():
    results = {}
    for name, sample in load_samples().items():
        reference = step_fit(sample, 0, outer_h=67.)
        rows = [step_fit(sample, width, h0=73., outer_h=67.) for width in (.01, .023, .05, .10)]
        for row in rows:
            row['change_from_smooth_67'] = row['chi2'] - reference['chi2']
        results[name] = dict(smooth_67=reference, steps=rows)
        if name == 'Pcal':
            def change(width):
                return step_fit(sample, width, h0=73., outer_h=67.)['chi2'] - reference['chi2']
            results[name]['local_crossings'] = {
                str(cost): brentq(lambda width: change(width) - cost, 0., .01, xtol=1.e-11)
                for cost in (1, 4)
            }
    dump('fixed_steps.json', results)


if __name__ == '__main__':
    main()
