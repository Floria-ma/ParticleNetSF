#!/usr/bin/env python3

# Compare the ParT regressed mass with the soft-drop mass in the 2024 hadronic VH analysis, for MC only.
#
# This is the counterpart of makeMassComparison.C, for the (scouting) trees of the hadronic channel.
# There are no gen-level categories: all MC samples are summed, and the plots are made separately
# for the leading (ak8) and the subleading (ak8_2) AK8 jet, and/or for the H and V candidates.
# note: the H and V candidates are the two leading AK8 jets, assigned with the ParT scores (Hidx)
#       as in plotShapesMultiTags.py; the H candidate is not necessarily the leading jet.
#
# For each jet two plots are produced, without and with the mass-consistency cut:
#   - a 2D histogram of the ParT mass versus the soft-drop mass,
#   - the soft-drop mass and the ParT mass distributions overlaid in a single plot.
#
# note: the event selection, the input files and the event weight are imported from the
#       hadronic analysis (vh_had.py and helper.py in PhysicsTools/PlotTools/VH/cards/rDataframeScripts),
#       so they follow any change made there.
# note: the plotting functions are taken from makeMassComparison.C, and the mass-consistency cut
#       from massConsistencyCut.h, so the plots are directly comparable with the ones of the SF analysis.
#       the mass-consistency cut is applied to the plotted jet only.

# import external modules
import os
import sys
import argparse
import ROOT

topdir = os.path.dirname(os.path.abspath(__file__))

# jets that can be plotted, and the labels written on the plots
JET_LABELS = {'ak8': 'Leading AK8 jet', 'ak8_2': 'Subleading AK8 jet',
              'H': 'H candidate', 'V': 'V candidate'}

# binning, separately for each mass definition
# note: the hadronic trees are not skimmed on the soft-drop mass (it extends to ~1 TeV),
#       while the selection in vh_had.py restricts the ParT mass of both jets to 40 - 200 GeV
#       (the cut is on the H and V candidates, which are the two leading jets in some order);
#       the soft-drop mass range is cut at 250 here, everything above ends up in the overflow bin.
# note: both use 5 GeV bins, so the two distributions remain directly comparable in the 1D plot.
BINS_SD = (50, 0., 250.)
BINS_PART = (32, 40., 200.)


def define_candidates(rdf):
    '''
    Define the H and V candidate variables used in the selections of vh_had.py,
    as in plotShapesMultiTags.py.
    '''
    rdf = rdf.Define('ak8_ParT_VVsQCD', '(ak8_ParT_WVsQCD+ak8_ParT_ZVsQCD*0.67)/1.67')
    rdf = rdf.Define('ak8_2_ParT_VVsQCD', '(n_ak8 > 1) ? (ak8_2_ParT_WVsQCD+ak8_2_ParT_ZVsQCD*0.67)/1.67 : 0')
    rdf = rdf.Define('Hidx', '(ak8_ParT_HVsQCD*ak8_2_ParT_VVsQCD) > (ak8_2_ParT_HVsQCD*ak8_ParT_VVsQCD) ? 0 : 1')
    for var in ['pt', 'sdmass', 'ParT_resonanceMass', 'ParT_HVsQCD', 'ParT_VVsQCD',
                'ParT_HbbVsHcc', 'ParT_HbbVsQCD', 'ParT_HccVsQCD', 'ParT_HqqVsQCD']:
        rdf = rdf.Define(f'H_{var}', f'(Hidx==0) ? ak8_{var} : ak8_2_{var}')
        rdf = rdf.Define(f'V_{var}', f'(Hidx==1) ? ak8_{var} : ak8_2_{var}')
    return rdf


def region_cut(vh_had, region):
    '''
    Selection of a region, given as <flavtag region>[:<mass region>] from vh_had.py,
    where the flavtag region can also be "common" (no selection on top of the common one).
    '''
    flavtag, _, massregion = region.partition(':')
    cuts = []
    if flavtag != 'common':
        if flavtag not in vh_had.flavtag_regions:
            raise Exception(f'Region {flavtag} not found in vh_had.flavtag_regions;'
                            f' available: {list(vh_had.flavtag_regions.keys())}')
        cuts.append(vh_had.flavtag_regions[flavtag])
    if massregion:
        if massregion not in vh_had.mass_regions:
            raise Exception(f'Region {massregion} not found in vh_had.mass_regions;'
                            f' available: {list(vh_had.mass_regions.keys())}')
        cuts.append(vh_had.mass_regions[massregion])
    return ' && '.join(f'({cut})' for cut in cuts)


def hist_names(jet, masscons):
    suffix = f'_{jet}' + ('_masscons' if masscons else '')
    return {'2d': 'h2d_ParTmass_vs_sdmass' + suffix,
            'sd': 'h1d_sdmass' + suffix,
            'part': 'h1d_ParTmass' + suffix}


def book_sample(vh_had, getWeight, key, files, regions, jets, selection, args):
    '''
    Book the histograms of one sample (not yet filled),
    as a dict (region, jet, masscons) -> dict of histogram kind -> RDF result.
    '''
    rdf = ROOT.RDataFrame('Events', files)
    rdf = define_candidates(rdf)
    rdf = rdf.Define('CombinedWeight', getWeight(key, args.year, args.vptmin, 'had'))
    base = rdf.Filter(selection)

    results = {}
    for region in regions:
        cut = region_cut(vh_had, region)
        df_region = base.Filter(cut) if cut else base
        for jet in jets:
            c_masscons = str(ROOT.massConsistencyCutString(f'{jet}_sdmass', f'{jet}_ParT_resonanceMass'))
            for masscons in [False, True]:
                df = df_region.Filter(c_masscons) if masscons else df_region
                names = hist_names(jet, masscons)
                results[(region, jet, masscons)] = {
                    '2d': df.Histo2D(ROOT.RDF.TH2DModel(names['2d'], names['2d'], *BINS_SD, *BINS_PART),
                                     f'{jet}_sdmass', f'{jet}_ParT_resonanceMass', 'CombinedWeight'),
                    'sd': df.Histo1D(ROOT.RDF.TH1DModel(names['sd'], names['sd'], *BINS_SD),
                                     f'{jet}_sdmass', 'CombinedWeight'),
                    'part': df.Histo1D(ROOT.RDF.TH1DModel(names['part'], names['part'], *BINS_PART),
                                       f'{jet}_ParT_resonanceMass', 'CombinedWeight'),
                }
    return results


def region_dir(outputdir, region):
    return os.path.join(outputdir, region.replace(':', '_'))


if __name__=='__main__':

    # read command line arguments
    parser = argparse.ArgumentParser('Compare the ParT mass with the soft-drop mass in the hadronic VH analysis')
    parser.add_argument('--year', default='2024')
    parser.add_argument('--basedir', default='/eos/user/b/bribeiro/HadronicVH/treesScouting_Jun2_2024_had/',
                        help='Directory with the input trees (containing the mc/ subdirectory)')
    parser.add_argument('--vhdir', default=os.path.normpath(os.path.join(topdir,
                        '../PhysicsTools/PlotTools/VH/cards/rDataframeScripts')),
                        help='Directory with vh_had.py and helper.py of the hadronic analysis')
    parser.add_argument('--regions', default='common',
                        help='Comma-separated list of regions, each as <flavtag region>[:<mass region>]'
                             ' from vh_had.py, where the flavtag region can also be "common"'
                             ' (e.g. "common,HccHP_lowptH_nncut:goodVmass")')
    parser.add_argument('--jets', default='ak8,ak8_2',
                        help=f'Comma-separated list of jets to plot, from {list(JET_LABELS.keys())}')
    parser.add_argument('--samples', default=None,
                        help='Comma-separated list of samples (keys of vh_had.multisamples) to sum;'
                             ' default: all MC samples')
    parser.add_argument('--hptmin', type=float, default=0.)
    parser.add_argument('--vptmin', type=float, default=0.)
    parser.add_argument('--hptmax', type=float, default=-1.)
    parser.add_argument('--outputdir', default='plotting/mass_comparison_had')
    parser.add_argument('--threads', type=int, default=8)
    parser.add_argument('--fromfile', action='store_true',
                        help='Read the histograms from the output file of a previous run and only redo the plots')
    args = parser.parse_args()

    regions = args.regions.split(',')
    jets = args.jets.split(',')
    for jet in jets:
        if jet not in JET_LABELS: raise Exception(f'Jet {jet} not recognized; available: {list(JET_LABELS.keys())}')

    # standard ROOT settings, and the plotting functions of makeMassComparison.C
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.SetDefaultSumw2(True)
    ROOT.TH1.AddDirectory(False)
    ROOT.gInterpreter.AddIncludePath(topdir)
    if ROOT.gROOT.LoadMacro(os.path.join(topdir, 'makeMassComparison.C')) != 0:
        raise Exception('Could not load makeMassComparison.C')
    ROOT.setTDRStyle()
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetOptFit(0)
    ROOT.gStyle.SetPalette(ROOT.kBird)

    # get the histograms, indexed by (region, jet, masscons, histogram kind)
    hists = {}
    if not args.fromfile:

        # import the selection, samples and weights of the hadronic analysis
        sys.path.insert(0, args.vhdir)
        import vh_had
        from helper import getWeight

        samples = [key for key in vh_had.multisamples.keys() if key != 'data_obs']
        if args.samples is not None:
            samples = args.samples.split(',')
            for key in samples:
                if key not in vh_had.multisamples or key == 'data_obs':
                    raise Exception(f'Sample {key} is not an MC sample of vh_had.multisamples.')

        selection = f'({vh_had.common_selections}) && V_pt>{args.vptmin} && H_pt>{args.hptmin}'
        if args.hptmax > 0: selection += f' && H_pt<={args.hptmax}'
        print(f'Common selection: {selection}')
        for region in regions: print(f'Region {region}: {region_cut(vh_had, region) or "(no additional selection)"}')

        # book the histograms for all samples, then fill them in one go
        ROOT.ROOT.EnableImplicitMT(args.threads)
        booked = []
        for key in samples:
            files = [os.path.join(args.basedir, f) for f in vh_had.multisamples[key][0].split(';')]
            print(f'Booking sample {key}, with files {files}')
            booked.append(book_sample(vh_had, getWeight, key, files, regions, jets, selection, args))
        ROOT.RDF.RunGraphs([res for sample in booked for hdict in sample.values() for res in hdict.values()])

        # sum the samples
        for sample in booked:
            for (region, jet, masscons), hdict in sample.items():
                for kind, res in hdict.items():
                    hkey = (region, jet, masscons, kind)
                    if hkey not in hists: hists[hkey] = res.GetValue().Clone()
                    else: hists[hkey].Add(res.GetValue())

        # store the histograms, so the plotting can be redone with --fromfile
        # note: the file is updated rather than recreated, so the histograms of jets
        #       that were not run this time (e.g. ak8 when running H,V) are kept.
        for region in regions:
            os.makedirs(region_dir(args.outputdir, region), exist_ok=True)
            histfile = os.path.join(region_dir(args.outputdir, region), f'mass_comparison_had_{args.year}.root')
            fout = ROOT.TFile.Open(histfile, 'UPDATE')
            for hkey, hist in hists.items():
                if hkey[0]==region: hist.Write('', ROOT.TObject.kOverwrite)
            fout.Close()
            print(f'Wrote histograms to {histfile}')

    else:
        for region in regions:
            histfile = os.path.join(region_dir(args.outputdir, region), f'mass_comparison_had_{args.year}.root')
            print(f'Reading histograms from {histfile}')
            fin = ROOT.TFile.Open(histfile, 'READ')
            if not fin or fin.IsZombie(): raise Exception(f'Could not open {histfile}')
            for jet in jets:
                for masscons in [False, True]:
                    for kind, name in hist_names(jet, masscons).items():
                        hist = fin.Get(name)
                        if not hist: raise Exception(f'Histogram {name} not found in {histfile}')
                        hist.SetDirectory(0)
                        hists[(region, jet, masscons, kind)] = hist
            fin.Close()

    # make the plots, and print the efficiency of the mass-consistency cut
    # note: the yields are taken from the soft-drop mass histograms including under- and overflow.
    def yield_of(hist): return hist.Integral(0, hist.GetNbinsX()+1)
    print('\nEfficiency of the mass-consistency cut:')
    print(f'{"region":30s} {"jet":>6s} {"all":>12s} {"pass":>12s} {"eff":>10s}')
    for region in regions:
        outdir = region_dir(args.outputdir, region)
        os.makedirs(outdir, exist_ok=True)
        for jet in jets:
            nall = yield_of(hists[(region, jet, False, 'sd')])
            npass = yield_of(hists[(region, jet, True, 'sd')])
            eff = 100.*npass/nall if nall > 0 else 0.
            print(f'{region:30s} {jet:>6s} {nall:12.1f} {npass:12.1f} {eff:9.1f}%')
            for masscons in [False, True]:
                tag = f'{jet}_{args.year}' + ('_masscons' if masscons else '')
                ROOT.plot2D(hists[(region, jet, masscons, '2d')], JET_LABELS[jet], args.year, outdir, tag, masscons)
                ROOT.plot1DOverlay(hists[(region, jet, masscons, 'sd')], hists[(region, jet, masscons, 'part')],
                                   JET_LABELS[jet], args.year, outdir, tag,
                                   f'mass-cons. eff. = {eff:.1f}%' if masscons else '',
                                   ROOT.massConsistencyCutLabel() if masscons else '')
