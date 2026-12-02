#!/usr/bin/env python

# Tools for translating working point definitions into score ranges.
#
# The json files in the 'wps' folder define, for each year, a mapping
# of a label (e.g. a mistag rate or a purity tag) to a score threshold,
# for example: {"2024": {"LP": 0.58, "MP": 0.78, "HP": 0.93}}.
# All the steps in the chain, however, work with a score *range*
# (wpmin, wpmax), where the "pass" region is defined as
# wpmin < score <= wpmax (and the "fail" region as its complement).
# The functions below make the translation between the two.


# spelling of the upper edge of the score axis in the output file names
# (kept as a literal string instead of a formatted float for backward compatibility)
WPMAX = '1.00'


def format_wp(wp):
    '''
    Format a working point value the way it appears in the output file names.
    '''
    if isinstance(wp, str): return wp
    if float(wp) == 1.: return WPMAX
    return f'{wp}'


def wp_to_float(wp):
    '''
    Convert a working point value to a float,
    also accepting the 'p' notation used in histogram names (e.g. '0p75').
    '''
    if isinstance(wp, str): return float(wp.replace('p', '.'))
    return float(wp)


def get_wp_ranges(wps, mode='exclusive'):
    '''
    Convert the working point definitions for a single year into score ranges.

    Input arguments:
    - wps: dict mapping a label to either a single score threshold,
      or an explicit [min, max] score range.
    - mode: how to turn single thresholds into ranges.
      - 'exclusive': orthogonal (i.e. non-overlapping) ranges,
        running from each threshold to the next higher one
        (and to 1.00 for the highest threshold).
      - 'inclusive': nested ranges, running from each threshold to 1.00.
      Note: explicit [min, max] ranges are always used as they are.

    Returns:
    a list of (label, wpmin, wpmax) tuples, ordered by increasing wpmin,
    where wpmin and wpmax are strings, as they are passed to the ROOT macros
    (and used in the output file names).
    '''

    # check the mode
    allowed_modes = ['exclusive', 'inclusive']
    if mode not in allowed_modes:
        msg = f'Working point mode {mode} not recognized;'
        msg += f' options are {allowed_modes}.'
        raise Exception(msg)

    # split explicit ranges from single thresholds
    ranges = {}
    thresholds = {}
    for label, value in wps.items():
        if isinstance(value, (list, tuple)):
            if len(value) != 2:
                msg = f'Working point {label} is defined as {value},'
                msg += ' but an explicit range must have exactly two elements.'
                raise Exception(msg)
            ranges[label] = (value[0], value[1])
        else: thresholds[label] = value

    # turn the single thresholds into ranges
    ordered = sorted(thresholds.keys(), key=lambda label: wp_to_float(thresholds[label]))
    for idx, label in enumerate(ordered):
        wpmin = thresholds[label]
        if mode == 'exclusive' and idx < len(ordered)-1: wpmax = thresholds[ordered[idx+1]]
        else: wpmax = 1.
        ranges[label] = (wpmin, wpmax)

    # format and order by increasing lower edge
    res = [(label, format_wp(wpmin), format_wp(wpmax)) for label, (wpmin, wpmax) in ranges.items()]
    res.sort(key=lambda item: wp_to_float(item[1]))
    return res


def get_all_wp_ranges(working_points, years, mode='exclusive', doprint=False):
    '''
    Same as get_wp_ranges, but for multiple years at once.
    Returns a dict matching each year to its list of (label, wpmin, wpmax) tuples.
    '''
    res = {year: get_wp_ranges(working_points[year], mode=mode) for year in years}
    if doprint:
        print(f'Will use the following score ranges ({mode} working points):')
        for year, wpranges in res.items():
            print(f'  {year}:')
            for label, wpmin, wpmax in wpranges:
                print(f'    - {label}: {wpmin} - {wpmax}')
    return res
