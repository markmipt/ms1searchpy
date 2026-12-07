import os
import numpy as np
from itertools import compress
from scipy.stats import scoreatpercentile, rankdata
from scipy.optimize import curve_fit
import operator
from copy import copy, deepcopy
from collections import defaultdict, Counter
from pyteomics import parser, mass, auxiliary as aux, achrom
try:
    from pyteomics import cmass
except ImportError:
    cmass = mass
import subprocess
import tempfile
import pandas as pd
import matplotlib
matplotlib.use('Agg')
# import multiprocessing
# from multiprocessing import Queue, Process, cpu_count
# multiprocessing.set_start_method('fork', force=True)
try:
    import seaborn
    seaborn.set(rc={'axes.facecolor':'#ffffff'})
    seaborn.set_style('whitegrid')
except:
    pass

from . import utils
from .utils_figures import plot_outfigures
import lightgbm as lgb
SEED = 50
import warnings
warnings.formatwarning = lambda msg, *args, **kw: str(msg) + '\n'

import logging
import numpy
import pandas
from sklearn import metrics
import csv
import ast
from math import factorial, ceil
import psm_utils
import deeplc

from scipy.spatial import cKDTree
def RNHS3(spectrum, theoretical, acc, acc_ppm=False, position=False):
    if 'norm' not in spectrum:
        spectrum['norm'] = spectrum['Isum']
    mz_array = spectrum['m/z array']
    score = 0
    mult = []
    match = {}
    match2 = {}
    total_matched = 0
    sumI = 0
    if '__KDTree' not in spectrum:
        spectrum['__KDTree'] = cKDTree(mz_array.reshape((mz_array.size, 1)))

    ind_dict = {}

    i_max = 0
    dist_all = []
    for ion, fragments in theoretical.items():
        dist, ind = spectrum['__KDTree'].query(fragments, distance_upper_bound=acc)
        mask1 = (dist != np.inf)

        ind_dict[ion] = ind

        if acc_ppm:
            ind = ind.clip(max=mz_array.size-1)
            nacc = np.where(dist / mz_array[ind] * 1e6 > acc_ppm)[0]
            mask2 = mask1.copy()
            mask2[nacc] = False
        else:
            mask2 = mask1
        nmatched = mask2.sum()
        if nmatched:
            total_matched += nmatched
            mult.append(factorial(nmatched))
            sumi = spectrum['intensity array'][ind[mask2]].sum()
            i_max = max(i_max, spectrum['intensity array'][ind[mask2]].max())
            sumI += sumi
            score += sumi# / spectrum['norm']
            dist_all.extend(dist[mask2])
        match[ion] = mask2
        match2[ion] = mask2

    norm_chimeric = sum(spectrum['intensity array'][spectrum['intensity array'] <= i_max])
    if i_max != 0:
        score = score / norm_chimeric
    else:
        score = 0
    # score = score / spectrum['norm']

    if not total_matched:
        return {'i_matched': [], 'score': 0, 'match': None, 'sumI': 0, 'dist': [], 'total_matched': 0, 'score_std': 0, 'IPGF': 0, 'IPGF2': 0, 'RNHS': 0}


    for m in mult:
        score *= m

    sumI = np.log10(sumI)

    outscore = score

    i_matched = []
    i_array = np.append(spectrum['intensity array'], 0)
    for ion in [('b', 1), ('y', 1)]:
        ind = ind_dict[ion]
        # i_matched.extend(i_array[ind][::-1])
        i_matched.extend(i_array[ind])

    i_matched = np.array(i_matched)
    i_matched = np.log2(i_matched/i_matched.sum() + 0.001)

    return {'i_matched': i_matched, 'score': outscore, 'match': match, 'sumI': sumI, 'dist': dist_all, 'total_matched': total_matched, 'score_std': 0, 'RNHS': score}




def getlabel(decoy):
    return -1 if decoy else 1



def get_features_for_pin(dataframe):
    feature_columns = dataframe.columns
    columns_to_remove = []
    for feature in feature_columns:
        if feature not in ['SpecId', 'Label', 'ScanNr', 'Peptide', 'Proteins',
                            'md', 'mods', 'Is', 'Scans', 'Isotopes', 'mzraw', 'nmasses', 'rt',
                        'av', 'ch', 'im', 'mass_diff', 'rt_diff', 'plen', 
                        'rt_diff_abs', 'rt_diff_abs_pdiff', 'rt_diff_abs_prank', 'rt_diff_abs_pnorm',
                        'mass_diff_abs', 'mass_diff_abs_pdiff', 'mass_diff_abs_pnorm',
                        'id_count', 'hyperscore', 'hyperscore3', 'b_count', 'y_count',
                        'sf', 'massdiff_ppm', 
                        'Sulfur.Signal', 'Sulfur.feature_2', 'c_MC', 'sulfur_score',
                        ]:
            if not feature.startswith('mass shift'):
                if not feature.startswith('c_'):
                    columns_to_remove.append(feature)
    feature_columns = feature_columns.drop(columns_to_remove)
    return feature_columns


def get_best_model(deeplc_path, trans_table, ns, nr, ns2, nr2, false_seqs, true_seqs_full_for_calibration, false_ids, false_rts, args):

    if deeplc_path:


        nsx2 = [utils.mods_for_deepLC4(seq, trans_table) for seq in ns2]
        nsx = [utils.mods_for_deepLC4(seq, trans_table) for seq in ns]

        # nsx2 = [utils.mods_for_deepLC4(seq, aa_to_psi) for seq in ns2]
        # nsx = [utils.mods_for_deepLC4(seq, aa_to_psi) for seq in ns]

        psm_list_tmp = []
        for idx, (pepseq, peprt) in enumerate(zip(nsx2, nr2)):
            psm_list_tmp.append(psm_utils.PSM(peptidoform=pepseq, spectrum_id=idx+1, retention_time=peprt))
        psms_list_calib = psm_utils.PSMList(psm_list=psm_list_tmp)

        psm_list_tmp = []
        for idx, (pepseq, peprt) in enumerate(zip(nsx, nr)):
            psm_list_tmp.append(psm_utils.PSM(peptidoform=pepseq, spectrum_id=idx+1, retention_time=peprt))
        psms_list_check = psm_utils.PSMList(psm_list=psm_list_tmp)

        psm_list_tmp = []
        false_seqs_list = list(set(false_seqs))
        for idx, pepseq in enumerate(false_seqs_list):
            psm_list_tmp.append(psm_utils.PSM(peptidoform=pepseq, spectrum_id=idx+1, retention_time=0))
        psm_list_false = psm_utils.PSMList(psm_list=psm_list_tmp)


        preds_all_calib = deeplc.predict(psms_list_calib, return_matrix=True)
        preds_all_check = deeplc.predict(psms_list_check, return_matrix=True)
        preds_all_false = deeplc.predict(psm_list_false, return_matrix=True)

        # dlc = DeepLC(verbose=False, batch_num=args['deeplc_batch_num'], path_model=path_model, write_library=write_library, use_library=path_to_lib, pygam_calibration=False)

        df_for_check = pd.DataFrame({
            'seq': ns,
            # 'modifications': [utils.mods_for_deepLC(seq, aa_to_psi) for seq in ns],
            'tr': nr,
        })


        rt_min_clip = min(nr2)
        rt_max_clip = max(nr2)

        XRT_sigma_best = 1e6
        best_calib = None

        if args['deeplc_model'] >= 0:
            check_range = [args['deeplc_model'], ]
        else:
            check_range = range(len(preds_all_calib[0]))

        ar_sigmas = []
        ar_scores = []
        final_ranks = []

        len_nr_koef = int(len(nr) * 0.33)

        false_seqs_arr = np.asarray(false_seqs_list)
        sort_idx = np.argsort(false_seqs_arr)
        mapped_indices = sort_idx[np.searchsorted(false_seqs_arr, false_seqs, sorter=sort_idx)]

        cal_set = set(true_seqs_full_for_calibration)
        unique_is_target = np.fromiter((s in cal_set for s in false_seqs_arr), dtype=bool, count=len(false_seqs_arr))
        idx_for_v1 = unique_is_target[mapped_indices]
        n_v1 = int(idx_for_v1.sum())

        id_order = np.argsort(false_ids)
        s_ids = false_ids[id_order]
        combined_idx = mapped_indices[id_order]
        false_rts_sorted = false_rts[id_order]
        is_target_bool = idx_for_v1[id_order]

        n_total = len(s_ids)
        starts = np.empty(n_total, dtype=bool)
        starts[0] = True
        starts[1:] = s_ids[1:] != s_ids[:-1]

        start_indices = np.flatnonzero(starts)
        group_sizes = np.diff(np.append(start_indices, n_total))
        group_ids = np.repeat(np.arange(len(start_indices)), group_sizes)

        target_rows = np.flatnonzero(is_target_bool)
        target_groups = group_ids[target_rows]
        target_combined_idx = combined_idx[target_rows]
        target_rts = false_rts_sorted[target_rows]

        target_dtype = preds_all_calib.dtype
        precomputed_mtr = utils._chunked_median(np.asarray(nr2, dtype=target_dtype), split_cal=25)

        preds_calib_mat = np.asarray(preds_all_calib[:, check_range])
        preds_check_mat = np.asarray(preds_all_check[:, check_range])

        n_models = len(check_range)
        calibrations = [None] * n_models
        sigmas = np.empty(n_models, dtype=np.float64)

        for i in range(n_models):
            cal_params = utils.calibrate_preds_func_for_sorted(
                measured_tr=nr2,
                predicted_tr=preds_calib_mat[:, i],
                split_cal=25,
                precomputed_mtr_mean=precomputed_mtr,
            )
            preds3 = np.clip(utils.calibration_core2(preds_check_mat[:, i], cal_params), rt_min_clip, rt_max_clip)
            rt_diff_abs = np.abs(preds3 - nr)
            sigmas[i] = np.partition(rt_diff_abs, len_nr_koef)[len_nr_koef] / 0.675
            calibrations[i] = cal_params

        del preds_calib_mat, preds_check_mat

        order = np.argsort(sigmas)
        ar_sigmas = sigmas.tolist()
        ar_scores = [0.001] * n_models
        final_ranks = (sigmas / 0.001).tolist()
        best_model_score = 1e6

        diffs_by_id = np.empty(n_total, dtype=np.float64)

        for i in order:
            sigma = sigmas[i]
            if sigma > best_model_score:
                break

            model_idx = check_range[i]
            preds2_false = np.asarray(preds_all_false[:, model_idx])
            preds_false = np.clip(utils.calibration_core2(preds2_false, calibrations[i]), rt_min_clip, rt_max_clip)

            np.subtract(preds_false[combined_idx], false_rts_sorted, out=diffs_by_id)
            np.abs(diffs_by_id, out=diffs_by_id)

            group_mins = np.minimum.reduceat(diffs_by_id, start_indices)

            target_diffs = np.abs(preds_false[target_combined_idx] - target_rts)
            target_is_min = (target_diffs == group_mins[target_groups])

            if np.any(target_is_min):
                is_min = (diffs_by_id == np.repeat(group_mins, group_sizes))
                min_counts = np.add.reduceat(is_min.view(np.uint8), start_indices)
                v_score = np.count_nonzero(target_is_min & (min_counts[target_groups] == 1)) / n_v1
            else:
                v_score = 0.0

            if v_score > 0:
                final_rank = sigma / v_score
                ar_scores[i] = v_score
                final_ranks[i] = final_rank
                if final_rank <= best_model_score:
                    best_model_score = final_rank



        final_ranks = np.array(final_ranks)

        model_idx = np.argmin(final_ranks)
        top5_indices = np.argsort(final_ranks)[:5]

        for i in top5_indices:
            logger.info(
                'Top DeepLC model #%d | final_rank: %.4f | score: %.4f | RT std: %.2f min',
                check_range[i], final_ranks[i], ar_scores[i], ar_sigmas[i]
            )


        preds2_calib = preds_all_calib[:, model_idx]
        calibrate_dict = utils.calibrate_preds_func_for_sorted(measured_tr=nr2, predicted_tr=preds2_calib, split_cal=25)

        best_calib = (calibrate_dict, rt_min_clip, rt_max_clip, model_idx)
        logger.info('Using DeepLC model #%d', model_idx)

        calibrate_dict, rt_min_clip, rt_max_clip, model_idx = best_calib
        preds2_check = np.array([preds_current[model_idx] for preds_current in preds_all_check])
        preds3 = utils.calibration_core2(preds2_check, calibrate_dict)
        preds3 = preds3.clip(rt_min_clip, rt_max_clip)

        df_for_check['pr'] = preds3

        rt_diff_tmp = df_for_check['pr'] - df_for_check['tr']


        if args['rd_correction'] == 1:
            df_for_check['rt_diff_tmp'] = df_for_check['pr'] - df_for_check['tr']
            df_for_check['plen'] = df_for_check['seq'].apply(lambda x: len(x))
            rt_cor_dict = df_for_check.groupby('plen')['rt_diff_tmp'].median().to_dict()

            min_key_cor = min(list(rt_cor_dict.keys()))
            max_key_cor = max(list(rt_cor_dict.keys()))

            for plen in range(args['lmin'], args['lmax']+1):
                if plen not in rt_cor_dict:
                    if plen < min_key_cor:
                        rt_cor_dict[plen] = rt_cor_dict[min_key_cor]
                    elif plen > max_key_cor:
                        rt_cor_dict[plen] = rt_cor_dict[max_key_cor]
                    else:
                        logger.info('???')
            

            rt_diff_tmp = df_for_check.apply(lambda x: x['rt_diff_tmp'] - rt_cor_dict[x['plen']], axis=1)

        else:
            rt_cor_dict = False

        opt_bin_val = opt_bin(rt_diff_tmp)
        XRT_shift, XRT_sigma, covvalue = calibrate_RT_gaus(opt_bin_val, -min(rt_diff_tmp), max(rt_diff_tmp), rt_diff_tmp, zero_shift=False)

    else:

        RC = achrom.get_RCs_vary_lcp(ns, nr, metric='mae')
        RT_pred = np.array([achrom.calculate_RT(s, RC) for s in ns])

        rt_diff_tmp = RT_pred - nr

        rt_min_clip = min(nr)
        rt_max_clip = max(nr)

        XRT_shift, XRT_sigma, covvalue = calibrate_RT_gaus_full(rt_diff_tmp, zero_shift=False)
        rt_cor_dict = False
        best_calib = False

    return XRT_shift, XRT_sigma, covvalue, rt_min_clip, rt_max_clip, rt_cor_dict, best_calib


def divide_chunks(l, n):
    for i in range(0, len(l), n):
        yield l[i:i + n]


def get_fragment_mass_tol(spectrum, theor, acc):
    """A function for obtaining optimal fragment mass tolerance, dynamic range"""
    acc = acc

    maxfrag_charge = 1

    if '__KDTree' not in spectrum:
        spectrum['__KDTree'] = cKDTree(spectrum['m/z array'].reshape((spectrum['m/z array'].size, 1)))

    dist_total = np.array([])
    dist_total_tmp = np.array([])
    iar_total = np.array([])
    i_max = 0
    match2 = {}
    for ion, fragments in theor.items():
        n = fragments.size
        dist, ind = spectrum['__KDTree'].query(fragments, distance_upper_bound=acc)
        mask = (dist != np.inf)

        dist_total = np.append(dist_total, 1e6 * dist[mask] / spectrum['m/z array'][ind[mask]])
        dist_total_tmp  = np.append(dist_total_tmp, dist[mask])
        match2[ion] = mask


        nmatched = mask.sum()
        if nmatched:
            iar_total  = np.append(iar_total, spectrum['intensity array'][ind[mask]])
            i_max = max(i_max, spectrum['intensity array'][ind[mask]].max())

    yions = match2[('y', 1)]
    bions = match2[('b', 1)]
    new_params = {}
    if dist_total.size:
        new_params['fmt'] = dist_total
        new_params['fmt_neutral'] = dist_total_tmp
        new_params['bions'] = bions
        new_params['yions'] = yions
        new_params['iar'] = iar_total / spectrum['intensity array'].max()#i_max
    else:
        new_params['fmt'] = []
        new_params['fmt_neutral'] = []
        new_params['bions'] = []
        new_params['yions'] = []
        new_params['iar'] = []
    return new_params





logger = logging.getLogger(__name__)

def worker_RT(qin, qout, shift, step, RC=False, ns=False, nr=False, win_sys=False):
    pepdict = dict()
    maxval = len(qin)
    start = 0
    while start + shift < maxval:
        item = qin[start+shift]
        pepdict[item] = achrom.calculate_RT(item, RC)
        start += step
    if win_sys:
        return pepdict
    else:
        qout.put(pepdict)
        qout.put(None)


def get_sigma_simple(rt_diff_tmp):
    rt_diff_tmp_abs = np.abs(rt_diff_tmp)
    rt_diff_tmp = rt_diff_tmp[np.argsort(rt_diff_tmp_abs)]
    len_rt_diff_tmp = len(rt_diff_tmp)
    return max(np.abs(rt_diff_tmp[:int(len_rt_diff_tmp*0.25)])) / 0.3186

def get_best_calibration_thresholds(args, resdict2, Is, pept_prot, protsN, isdecoy_key, prefix, escore, isdecoy):

    best_ids = 0
    best_intensity_calibration = 0
    I_arr = Is[resdict2['iorig']]

    # i_range_check = []
    # for perc_val in range(5, 100, 5):
    #     i_range_check.append(scoreatpercentile(I_arr, perc_val))
    i_range_check = np.percentile(I_arr, range(5, 100, 5))[::-1]

    cnt_worse = 0

    for cur_intensity_calibration in i_range_check:

        if cnt_worse >= 3:
            break

        e_ind = I_arr >= cur_intensity_calibration
        resdict3 = filter_results(resdict2, e_ind)

        p1 = set(resdict3['seqs'])

        if len(p1):

            # Calculate basic protein scores including homologues
            prots_spc, p = calc_protein_scores(p1, pept_prot, protsN, isdecoy_key, prefix, best_base_results=False, p=False, hide_output=True)

            n = len(prots_spc)

            scores = np.fromiter((escore(x) for x in prots_spc.items()), dtype=np.float64, count=n)
            decoys = np.fromiter((isdecoy(x) for x in prots_spc.items()), dtype=bool, count=n)
            decoys_sorted = decoys[np.argsort(scores)]
            cum_decoys = np.cumsum(decoys_sorted)
            valid = np.flatnonzero(cum_decoys <= (0.05 / 1.05) * np.arange(1, n + 1))
            if valid.size:
                cutoff = valid[-1]
                identified_proteins = int((cutoff + 1) - cum_decoys[cutoff])
            else:
                identified_proteins = 0

            # identified_proteins = len(aux.filter(prots_spc.items(), fdr=0.05, key=escore, is_decoy=isdecoy, remove_decoy=True, formula=1,
            #                             full_output=True))
            # filtered_prots000 = aux.filter(prots_spc.items(), fdr=0.05, key=escore, is_decoy=isdecoy, remove_decoy=True, formula=1,
            #                             full_output=True)

            # identified_proteins000 = len(filtered_prots000)
            # identified_proteins = len(filtered_prots000)

            if identified_proteins >= best_ids:
                best_ids = identified_proteins
                best_intensity_calibration = cur_intensity_calibration
                cnt_worse = 0
            else:
                cnt_worse += 1

    return best_intensity_calibration


def calc_protein_scores(p1, pept_prot, protsN, isdecoy_key, prefix, best_base_results=False, p=False, hide_output=False):

    if best_base_results is not False:

        sorted_proteins_names = sorted(best_base_results.items(), key=lambda x: -x[1])
        sorted_proteins_names_dict = {}
        for idx, k in enumerate(sorted_proteins_names):
            sorted_proteins_names_dict[k[0]] = idx
    else:
        sorted_proteins_names_dict = False

    prots_spc2 = Counter()#defaultdict(set)
    # for pep, proteins in pept_prot.items():
    for pep in p1:
        proteins = pept_prot[pep]
        # if pep in p1:
        if sorted_proteins_names_dict is not False:
            best_pos = min(sorted_proteins_names_dict[k] for k in proteins)
            for protein in proteins:
                if sorted_proteins_names_dict[protein] == best_pos:
                    # prots_spc2[protein].add(pep)
                    prots_spc2[protein] += 1
        else:
            for protein in proteins:
                # prots_spc2[protein].add(pep)
                prots_spc2[protein] += 1


    names_list = list(protsN.keys())
    n_arr = np.fromiter(protsN.values(), dtype=np.int64, count=len(names_list))
    v_arr = np.array([prots_spc2[k] for k in names_list], dtype=np.int64)
    # v_arr = np.fromiter(
        # (len(prots_spc2[k]) if k in prots_spc2 else 0 for k in names_list),
        # dtype=np.int64,
        # count=len(names_list)
    # )

    # for k in protsN:
    #     if k not in prots_spc2:
    #         prots_spc2[k] = set([])
    # prots_spc = dict((k, len(v)) for k, v in prots_spc2.items())

    # names_arr = np.array(list(prots_spc.keys()))
    # v_arr = np.array(list(prots_spc.values()))
    # n_arr = np.array([protsN[k] for k in prots_spc])

    if p is False:
        decoy_mask = np.fromiter((isdecoy_key(k) for k in names_list), dtype=bool, count=len(names_list))
        p = v_arr[decoy_mask].mean() / n_arr[decoy_mask].mean()
        if not hide_output:
            logger.info('Probability of random match for theoretical peptide = %.3f', p)


    # if p is False:
    #     top100decoy_score = [prots_spc.get(dprot, 0) for dprot in protsN if isdecoy_key(dprot)]
    #     top100decoy_N = [val for key, val in protsN.items() if isdecoy_key(key)]
    #     p = np.mean(top100decoy_score) / np.mean(top100decoy_N)
    #     # logger.info('Probability of random match for theoretical peptide = %.3f', (np.mean(top100decoy_score) / np.mean(top100decoy_N)))
    #     if not hide_output:
    #         logger.info('Probability of random match for theoretical peptide = %.3f', (np.mean(top100decoy_score) / np.mean(top100decoy_N)))


    # prots_spc = dict()
    all_pvals = utils.calc_sf_all(v_arr, n_arr, p)
    prots_spc = dict(zip(names_list, all_pvals))
    # for idx, k in enumerate(names_arr):
    #     prots_spc[k] = all_pvals[idx]

    if best_base_results is not False:
        checked = set()
        prefix_len = len(prefix)
        for k, v in list(prots_spc.items()):
            if k not in checked:
                if isdecoy_key(k):
                    target_k = k[prefix_len:]# if k.startswith(prefix) else k.replace(prefix, '')
                    if prots_spc.get(target_k, -1e6) > v:
                        del prots_spc[k]
                        checked.add(target_k)
                else:
                    decoy_k = prefix + k
                    if prots_spc.get(decoy_k, -1e6) > v:
                        del prots_spc[k]
                        checked.add(decoy_k)

    # if best_base_results is not False:
    #     checked = set()
    #     for k, v in list(prots_spc.items()):
    #         if k not in checked:
    #             if isdecoy_key(k):
    #                 if prots_spc.get(k.replace(prefix, ''), -1e6) > v:
    #                     del prots_spc[k]
    #                     checked.add(k.replace(prefix, ''))
    #             else:
    #                 if prots_spc.get(prefix + k, -1e6) > v:
    #                     del prots_spc[k]
    #                     checked.add(prefix + k)

    return prots_spc, p




def calibrate_RT_gaus_full(rt_diff_tmp, bin_if_inf=0.1, zero_shift=False):
    RT_left = -min(rt_diff_tmp)
    RT_right = max(rt_diff_tmp)

    try:
        start_width = (scoreatpercentile(rt_diff_tmp, 95) - scoreatpercentile(rt_diff_tmp, 5)) / 100
        XRT_shift, XRT_sigma, covvalue = calibrate_RT_gaus(start_width, RT_left, RT_right, rt_diff_tmp, zero_shift=zero_shift)
    except:
        start_width = (scoreatpercentile(rt_diff_tmp, 95) - scoreatpercentile(rt_diff_tmp, 5)) / 50
        XRT_shift, XRT_sigma, covvalue = calibrate_RT_gaus(start_width, RT_left, RT_right, rt_diff_tmp, zero_shift=zero_shift)
    if np.isinf(covvalue):
        XRT_shift, XRT_sigma, covvalue = calibrate_RT_gaus(bin_if_inf, RT_left, RT_right, rt_diff_tmp, zero_shift=zero_shift)
    if np.isinf(covvalue):
        try:
            XRT_shift, XRT_sigma, covvalue = calibrate_RT_gaus(1.0, RT_left, RT_right, rt_diff_tmp, zero_shift=zero_shift)
        except:
            XRT_shift, XRT_sigma, covvalue = 1e6, 1e6, 1e6
    return XRT_shift, XRT_sigma, covvalue

def final_iteration(resdict, mass_diff, rt_diff, pept_prot, protsN, base_out_name, prefix, isdecoy, isdecoy_key, escore, fdr, nproc, out_log=False, fname=False, prots_spc_basic2=False, output_all=True, separate_figures=False):
    n = nproc
    prots_spc_basic = dict()

    p1 = set(resdict['seqs'])

    pep_pid = defaultdict(set)
    pid_pep = defaultdict(set)
    banned_dict = dict()
    for pep, pid in zip(resdict['seqs'], resdict['ids']):

        pep_pid[pep].add(pid)
        pid_pep[pid].add(pep)
        if pep in banned_dict:
            banned_dict[pep] += 1
        else:
            banned_dict[pep] = 1

    if len(p1):
        prots_spc_final = dict()
        prots_spc_copy = False
        prots_spc2 = False
        unstable_prots = set()
        p0 = False

        names_arr = False
        tmp_spc_new = False
        decoy_set = False

        cnt_target_final = 0
        cnt_decoy_final = 0

        names_arr = np.array(list(protsN.keys()))
        n_arr = np.array([protsN[k] for k in names_arr])

        while 1:
            if not prots_spc2:

                best_match_dict = dict()
                n_map_dict = defaultdict(list)
                for k, v in protsN.items():
                    n_map_dict[v].append(k)

                decoy_set = set()
                for k in protsN:
                    if isdecoy_key(k):
                        decoy_set.add(k)


                prots_spc2 = defaultdict(set)
                for pep in p1:
                    proteins = pept_prot[pep]
                # for pep, proteins in pept_prot.items():
                #     if pep in p1:
                    for protein in proteins:
                        prots_spc2[protein].add(pep)
                unstable_prots = set(prots_spc2.keys())

                for k in protsN:
                    if k not in prots_spc2:
                        prots_spc2[k] = set([])
                prots_spc2 = dict(prots_spc2)

                top100decoy_N = sum([val for key, val in protsN.items() if isdecoy_key(key)])

                tmp_spc_new = {k: len(prots_spc2[k]) if k in prots_spc2 else 0 for k in protsN}


                top100decoy_score_tmp = {dprot: tmp_spc_new.get(dprot, 0) for dprot in decoy_set}
                top100decoy_score_tmp_sum = float(sum(top100decoy_score_tmp.values()))

            prots_spc = tmp_spc_new
            if not prots_spc_copy:
                prots_spc_copy = deepcopy(prots_spc)

            for v in decoy_set.intersection(unstable_prots):
                top100decoy_score_tmp_sum -= top100decoy_score_tmp[v]
                top100decoy_score_tmp[v] = prots_spc.get(v, 0)
                top100decoy_score_tmp_sum += top100decoy_score_tmp[v]
            p = top100decoy_score_tmp_sum / top100decoy_N

            n_change = set(protsN[k] for k in unstable_prots)
            if len(best_match_dict) == 0:
                n_change = sorted(n_change)
            # for n_val in n_change:
            #     for k in n_map_dict[n_val]:
            #         v = prots_spc[k]
            #         if n_val not in best_match_dict or v > prots_spc[best_match_dict[n_val]]:
            #             best_match_dict[n_val] = k

            get_spc = prots_spc.get
            for n_val in n_change:
                cur_best = best_match_dict.get(n_val)
                if cur_best is None or cur_best in unstable_prots:
                    best_match_dict[n_val] = max(n_map_dict[n_val], key=get_spc)


            n_arr_small = []
            names_arr_small = []
            v_arr_small = []



            max_k = 0

            for k, v in best_match_dict.items():
                num_matched = prots_spc[v]
                if num_matched >= max_k:

                    max_k = num_matched

                    n_arr_small.append(k)
                    names_arr_small.append(v)
                    v_arr_small.append(prots_spc[v])



            if not p0:
                p0 = float(p)

                prots_spc_tmp = dict()
                v_arr = np.array([prots_spc[k] for k in names_arr])
                all_pvals = utils.calc_sf_all(v_arr, n_arr, p)
                for idx, k in enumerate(names_arr):
                    prots_spc_tmp[k] = all_pvals[idx]

                sortedlist_spc = sorted(prots_spc_tmp.items(), key=operator.itemgetter(1))[::-1]
                if output_all:
                    with open(base_out_name + '_proteins_full_noexclusion.tsv', 'w') as output:
                        output.write('dbname\tscore\tmatched peptides\ttheoretical peptides\n')
                        for x in sortedlist_spc:
                            output.write('\t'.join((x[0], str(x[1]), str(prots_spc_copy[x[0]]), str(protsN[x[0]]))) + '\n')

            # prots_spc_basic = dict()
            all_pvals = utils.calc_sf_all(np.array(v_arr_small), n_arr_small, p)
            # for idx, k in enumerate(names_arr_small):
            #     prots_spc_basic[k] = all_pvals[idx]

            best_idx = int(np.argmax(all_pvals))
            best_prot = names_arr_small[best_idx]
            best_score = float(all_pvals[best_idx])
            # best_prot = utils.keywithmaxval(prots_spc_basic)
            # best_score = prots_spc_basic[best_prot]

            unstable_prots = set()
            if best_prot not in prots_spc_final:
                prots_spc_final[best_prot] = best_score
                banned_pids = set()
                for pep in prots_spc2[best_prot]:
                    for pid in pep_pid[pep]:
                        banned_pids.add(pid)
                for pid in banned_pids:
                    for pep in pid_pep[pid]:
                        banned_dict[pep] -= 1
                        if banned_dict[pep] == 0:
                            for bprot in pept_prot[pep]:
                                tmp_spc_new[bprot] -= 1
                                unstable_prots.add(bprot)


                if best_prot in decoy_set:
                    cnt_decoy_final += 1
                else:
                    cnt_target_final += 1


            else:

                prots_spc_basic = dict()
                v_arr = np.array([prots_spc[k] for k in names_arr])
                all_pvals = utils.calc_sf_all(v_arr, n_arr, p)
                for idx, k in enumerate(names_arr):
                    prots_spc_basic[k] = all_pvals[idx]

                for k, v in prots_spc_basic.items():
                    if k not in prots_spc_final:
                        prots_spc_final[k] = v

                break
            try:
                prot_fdr = cnt_decoy_final / cnt_target_final
            except:
                prot_fdr = 100.0
            if prot_fdr >= 12.5 * fdr:

                prots_spc_basic = dict()
                v_arr = np.array([prots_spc[k] for k in names_arr])
                all_pvals = utils.calc_sf_all(v_arr, n_arr, p)
                for idx, k in enumerate(names_arr):
                    prots_spc_basic[k] = all_pvals[idx]

                for k, v in prots_spc_basic.items():
                    if k not in prots_spc_final:
                        prots_spc_final[k] = v
                break

    if prots_spc_basic2 is False:
        prots_spc_basic2 = copy(prots_spc_final)
    else:
        prots_spc_basic2 = prots_spc_basic2
        for k in prots_spc_final:
            if k not in prots_spc_basic2:
                prots_spc_basic2[k] = 0





    prots_spc_final = dict.fromkeys(protsN, 0)

    num_iters = 10

    # if n == 0:
    #     try:
    #         n = cpu_count()
    #     except NotImplementedError:
    #         n = 1

    # if n == 1 or os.name == 'nt':
    qin = []
    qout = []
    for mass_koef in range(num_iters):
        rtt_koef = mass_koef
        qin.append((mass_koef, rtt_koef))
    qout = worker(qin, qout, mass_diff, rt_diff, resdict, protsN, pept_prot, isdecoy_key, isdecoy, fdr, prots_spc_basic2, True)

    for item, item2 in qout:
        if item2:
            prots_spc_copy = item2
        for k, v in item.items():
            prots_spc_final[k] += v 
        # for k in protsN:
        #     if k not in prots_spc_final:
        #         prots_spc_final[k] = [item.get(k, 0.0), ]
        #     else:
        #         prots_spc_final[k].append(item.get(k, 0.0))

    # else:
    #     qin = Queue()
    #     qout = Queue()

    #     for mass_koef in range(num_iters):
    #         rtt_koef = mass_koef
    #         qin.put((mass_koef, rtt_koef))

    #     for _ in range(n):
    #         qin.put(None)

    #     procs = []
    #     for proc_num in range(n):
    #         p = Process(target=worker, args=(qin, qout, mass_diff, rt_diff, resdict, protsN, pept_prot, isdecoy_key, isdecoy, fdr, prots_spc_basic2))
    #         p.start()
    #         procs.append(p)

    #     for _ in range(n):
    #         for item, item2 in iter(qout.get, None):
    #             if item2:
    #                 prots_spc_copy = item2
    #             for k, v in item.items():
    #                 prots_spc_final[k] += v 
    #             # for k in protsN:
    #             #     if k not in prots_spc_final:
    #             #         prots_spc_final[k] = [item.get(k, 0.0), ]
    #             #     else:
    #             #         prots_spc_final[k].append(item.get(k, 0.0))

    #     for p in procs:
    #         p.join()

    for k in prots_spc_final.keys():
        prots_spc_final[k] = prots_spc_final[k] / num_iters#np.mean(prots_spc_final[k])

    # prots_spc = deepcopy(prots_spc_final)
    prots_spc = prots_spc_final
    sortedlist_spc = sorted(prots_spc.items(), key=operator.itemgetter(1))[::-1]
    if output_all:
        with open(base_out_name + '_proteins_full.tsv', 'w') as output:
            output.write('dbname\tscore\tmatched peptides\ttheoretical peptides\tdecoy\n')
            for x in sortedlist_spc:
                output.write('\t'.join((x[0], str(x[1]), str(prots_spc_copy[x[0]]), str(protsN[x[0]]), str(isdecoy(x)))) + '\n')

    # checked = set()
    # for k, v in list(prots_spc.items()):
    #     if k not in checked:
    #         if isdecoy_key(k):
    #             if prots_spc.get(k.replace(prefix, ''), -1e6) > v:
    #                 del prots_spc[k]
    #                 checked.add(k.replace(prefix, ''))
    #         else:
    #             if prots_spc.get(prefix + k, -1e6) > v:
    #                 del prots_spc[k]
    #                 checked.add(prefix + k)
    checked = set()
    prefix_len = len(prefix)
    for k, v in list(prots_spc.items()):
        if k not in checked:
            if isdecoy_key(k):
                target_k = k[prefix_len:]# if k.startswith(prefix) else k.replace(prefix, '')
                if prots_spc.get(target_k, -1e6) > v:
                    del prots_spc[k]
                    checked.add(target_k)
            else:
                decoy_k = prefix + k
                if prots_spc.get(decoy_k, -1e6) > v:
                    del prots_spc[k]
                    checked.add(decoy_k)


    filtered_prots = aux.filter(prots_spc.items(), fdr=fdr, key=escore, is_decoy=isdecoy, remove_decoy=True, formula=1, full_output=True, correction=1)
    if len(filtered_prots) < 1:
        filtered_prots = aux.filter(prots_spc.items(), fdr=fdr, key=escore, is_decoy=isdecoy, remove_decoy=True, formula=1, full_output=True, correction=0)
    identified_proteins = 0

    for x in filtered_prots:
        identified_proteins += 1

    logger.info('TOP 5 identified proteins:')
    logger.info('dbname\tscore\tmatched peptides\ttheoretical peptides')
    for x in filtered_prots[:5]:
        logger.info('\t'.join((str(x[0]), str(x[1]), str(int(prots_spc_copy[x[0]])), str(protsN[x[0]]))))
    logger.info('Final stage search: identified proteins = %d', identified_proteins)







    if output_all:
        with open(base_out_name + '_proteins.tsv', 'w') as output:
            output.write('dbname\tscore\tmatched peptides\ttheoretical peptides\tdecoy\n')
            for x in filtered_prots:
                output.write('\t'.join((x[0], str(x[1]), str(prots_spc_copy[x[0]]), str(protsN[x[0]]), str(isdecoy(x)))) + '\n')

        if out_log or (fname and identified_proteins > 10):
            df1_peptides = pd.read_table(base_out_name + '_PFMs.tsv')
            df1_peptides['decoy'] = df1_peptides['proteins'].apply(lambda x: any(isdecoy_key(z) for z in x.split(';')))

            df1_proteins = pd.read_table(base_out_name + '_proteins_full.tsv')
            df1_proteins_f = pd.read_table(base_out_name + '_proteins.tsv')
            top_proteins = set(df1_proteins_f['dbname'])
            df1_peptides_f = df1_peptides[df1_peptides['proteins'].apply(lambda x: any(z in top_proteins for z in x.split(';')))]

            if fname and identified_proteins > 10:

                df0 = pd.read_table(os.path.splitext(fname)[0] + '.tsv')

                plot_outfigures(df0, df1_peptides, df1_peptides_f,
                    base_out_name, df_proteins=df1_proteins,
                    df_proteins_f=df1_proteins_f, prefix=prefix, separate_figures=separate_figures)

            if out_log is not False:
                df1_peptides_f = df1_peptides_f.sort_values(by='Intensity')
                df1_peptides_f = df1_peptides_f.drop_duplicates(subset='sequence', keep='last')
                dynamic_range_estimation = np.log10(df1_peptides_f['Intensity'].quantile(0.99)) - np.log10(df1_peptides_f['Intensity'].quantile(0.01))
                out_log.write('Estimated dynamic range in Log10 scale: %.1f\n' % (dynamic_range_estimation, ))
                out_log.write('Matched peptides for top-scored proteins: %d\n' % (len(df1_peptides_f), ))
                out_log.write('Identified proteins: %d\n' % (identified_proteins, ))
                out_log.close()

            return top_proteins

    else:
        top_proteins_fullinfo = []
        for x in filtered_prots:
            top_proteins_fullinfo.append((x[0], str(x[1]), str(prots_spc_copy[x[0]]), str(protsN[x[0]]), str(isdecoy(x))))


        return top_proteins_fullinfo

def noisygaus(x, a, x0, sigma, b):
    return a * np.exp(-(x - x0) ** 2 / (2 * sigma ** 2)) + b

def noisygaus_zero(x, a, sigma, b):
    return a * np.exp(-(x - 0) ** 2 / (2 * sigma ** 2)) + b

def calibrate_mass(bwidth, mass_left, mass_right, true_md):

    bbins = np.arange(-mass_left, mass_right, bwidth)
    H1, b1 = np.histogram(true_md, bins=bbins)
    b1 = b1 + bwidth
    b1 = b1[:-1]


    popt, pcov = curve_fit(noisygaus, b1, H1, p0=[1, np.median(true_md), 1, 1])
    mass_shift, mass_sigma = popt[1], abs(popt[2])
    return mass_shift, mass_sigma, pcov[0][0]

# opt_bin from IQMMA
def opt_bin(ar, border=16) :
    num_bins = 4
    bwidth = (max(ar) - min(ar))/num_bins
    bbins = np.arange(min(ar), max(ar), bwidth)
    H1, b1 = np.histogram(ar, bins=bbins)
    max_percent = 100*max(H1)/sum(H1)

    bestbins1 = num_bins
    bestbins2 = num_bins
    mxp2 = max_percent
    mxp1 = max_percent
    old_max_percent = max_percent
    i = 0
    j = 0
    while max_percent > border and i < 10000 :
        num_bins = num_bins*2
        bwidth = (max(ar) - min(ar))/num_bins
        bbins = np.arange(min(ar), max(ar), bwidth)
        H1, b1 = np.histogram(ar, bins=bbins)
        old_max_percent = max_percent
        max_percent = 100*max(H1)/sum(H1)
        if max_percent <= border :
            bestbins1 = num_bins
            mxp1 = max_percent
        if old_max_percent == max_percent :
            j += 1
        if j == 7 :
            logger.debug('Unable to reach border bin width')
            break
        i += 1
    i = 0
    while max_percent < border and i < 10000 :
        if num_bins < 16 :
            num_bins -= 1
        else :
            num_bins = round(num_bins/1.1, 0)

        bwidth = (max(ar) - min(ar))/num_bins
        bbins = np.arange(min(ar), max(ar), bwidth)
        H1, b1 = np.histogram(ar, bins=bbins)
        max_percent = 100*max(H1)/sum(H1)
        if max_percent < border :
            bestbins2 = num_bins
            mxp2 = max_percent
        i += 1
    if abs(mxp1 - border) < abs(mxp2 - border) :
        bestbins = bestbins1
    else :
        bestbins = bestbins2
    bwidth = (max(ar) - min(ar))/bestbins
    bbins = np.arange(min(ar), max(ar), bwidth)
    H1, b1 = np.histogram(ar, bins=bbins)
    max_percent = 100*max(H1)/sum(H1)

    return bwidth

def calibrate_RT_gaus(bwidth, mass_left, mass_right, true_md, zero_shift=False):

    bbins = np.arange(-mass_left, mass_right, bwidth)
    H1, b1 = np.histogram(true_md, bins=bbins)
    b1 = b1 + bwidth
    b1 = b1[:-1]

    if zero_shift:
        popt, pcov = curve_fit(noisygaus_zero, b1, H1, p0=[1, bwidth * 5, 1])
        mass_shift, mass_sigma = 0, abs(popt[1])
    else:
        popt, pcov = curve_fit(noisygaus, b1, H1, p0=[1, np.median(true_md), bwidth * 5, 1])
        mass_shift, mass_sigma = popt[1], abs(popt[2])
    return mass_shift, mass_sigma, pcov[0][0]


def process_file(args):
    utils.seen_target.clear()
    utils.seen_decoy.clear()
    args = utils.prepare_decoy_db(args)
    for filename in args['files']:

        # Temporary for pyteomics <= Version 4.5.5 bug
        from pyteomics import mass
        if 'H-' in mass.std_aa_mass:
            del mass.std_aa_mass['H-']
        if '-OH' in mass.std_aa_mass:
            del mass.std_aa_mass['-OH']

        # try:
        if 1:
            args['file'] = filename
            process_peptides(deepcopy(args))
        else:
            pass
        # except Exception as e:
        #     logger.error(e)
        #     logger.error('Search is failed for file: %s', filename)
    return 1



def prepare_peptide_processor(fname, args):
    global nmasses
    global rts
    global charges
    global ids
    global Is
    global Isums
    global Scans
    global Isotopes
    global mzraw
    global avraw
    global imraw
    global sulfurraw

    min_ch = args['cmin']
    max_ch = args['cmax']

    min_isotopes = args['i']
    min_scans = args['sc']

    logger.info('Reading file %s', fname)

    df_features = utils.iterate_spectra(fname, min_ch, max_ch, min_isotopes, min_scans, args['nproc'], args['check_unique'], args['systematic_mass_shift'])

    # Sort by neutral mass
    df_features = df_features.iloc[np.argsort(df_features['massCalib'].values)]
    # df_features = df_features.sort_values(by='massCalib')

    nmasses = df_features['massCalib'].values
    rts = df_features['rtApex'].values
    charges = df_features['charge'].values
    ids = df_features['id'].values
    Is = df_features['intensityApex'].values
    if 'intensitySum' in df_features.columns:
        Isums = df_features['intensitySum'].values
    else:
        Isums = df_features['intensityApex'].values
        logger.info('intensitySum column is missing in peptide features. Using intensityApex instead')

    Scans = df_features['nScans'].values
    Isotopes = df_features['nIsotopes'].values
    mzraw = df_features['mz'].values
    avraw = np.zeros(len(df_features))
    if len(set(df_features['FAIMS'])) > 1:
        imraw = df_features['FAIMS'].values
    else:
        imraw = df_features['im'].values

    sulfurraw = df_features['Sulfur.Signal'].values

    logger.info('Number of peptide isotopic clusters passed filters: %d', len(nmasses))

    aa_mass, aa_to_psi = utils.get_aa_mass_with_fixed_mods(args['fmods'], args['fmods_legend'])

    acc_l = args['ptol']
    acc_r = args['ptol']

    return {'aa_mass': aa_mass, 'aa_to_psi': aa_to_psi, 'acc_l': acc_l, 'acc_r': acc_r, 'args': args}, df_features

def get_resdict(it, **kwargs):

    resdict = {
        'seqs': [],
        'md': [],
        'mods': [],
        'iorig': [],
    }

    local_aa_mass = kwargs['aa_mass']
    term_mass = local_aa_mass.get('Nterm', 0.0) + local_aa_mass.get('Cterm', 0.0)
    acc_l = kwargs['acc_l']
    acc_r = kwargs['acc_r']

    for seqm in it:
        results = []
        m = cmass.fast_mass(seqm, aa_mass=local_aa_mass) + term_mass
        dm_l = acc_l * m / 1.0e6
        if acc_r == acc_l:
            dm_r = dm_l
        else:
            dm_r = acc_r * m / 1.0e6
        start = nmasses.searchsorted(m - dm_l)
        end = nmasses.searchsorted(m + dm_r, side='right')
        for i in range(start, end):
            massdiff = (m - nmasses[i]) / m * 1e6
            mods = 0

            resdict['seqs'].append(seqm)
            resdict['md'].append(massdiff)
            resdict['mods'].append(mods)
            resdict['iorig'].append(i)


    for k in list(resdict.keys()):
        if k != 'seqs':
            resdict[k] = np.array(resdict[k])
        else:
            resdict[k] = np.array(resdict[k], dtype=object)

    return resdict

# def get_resdict(it, **kwargs):
#     local_aa_mass = kwargs['aa_mass']
#     term_mass = local_aa_mass.get('Nterm', 0.0) + local_aa_mass.get('Cterm', 0.0)
#     acc_l = kwargs['acc_l'] * 1e-6
#     acc_r = kwargs['acc_r'] * 1e-6

#     seqs = list(it.keys())
#     if not seqs:
#         return {'seqs': [], 'md': [], 'mods': [], 'iorig': []}

#     masses = np.array(
#         [cmass.fast_mass(s, aa_mass=local_aa_mass) + term_mass for s in seqs],
#         dtype=np.float64
#     )

#     lower_bounds = masses * (1.0 - acc_l)
#     upper_bounds = masses * (1.0 + acc_r)

#     starts = np.searchsorted(nmasses, lower_bounds, side='left')
#     ends = np.searchsorted(nmasses, upper_bounds, side='right')

#     counts = ends - starts
#     valid_idx = np.flatnonzero(counts)

#     if len(valid_idx) == 0:
#         return {'seqs': [], 'md': [], 'mods': [], 'iorig': []}

#     res_seqs = []
#     res_md = []
#     res_iorig = []

#     for idx in valid_idx:
#         s = int(starts[idx])
#         e = int(ends[idx])
#         m = masses[idx]
        
#         md_chunk = ((m - nmasses[s:e]) / m * 1e6).tolist()
        
#         res_seqs.extend([seqs[idx]] * (e - s))
#         res_md.extend(md_chunk)
#         res_iorig.extend(range(s, e))

#     return {
#         'seqs': res_seqs,
#         'md': res_md,
#         'mods': [0] * len(res_seqs),
#         'iorig': res_iorig,
#     }



def filter_results(resultdict, idx):
    tmp = dict()
    for label in resultdict:
        tmp[label] = resultdict[label][idx]
    return tmp

def process_peptides(args):
    logger.info('Starting search...')

    fname_orig = args['file']
    if fname_orig.lower().endswith('mzml'):
        fname = os.path.splitext(fname_orig)[0] + '.features.tsv'
    else:
        fname = fname_orig

    fdr = args['fdr'] / 100
    # min_isotopes_calibration = args['ci']
    # min_scans_calibration = args['csc']
    try:
        outpath = args['o']
    except:
        outpath = False


    if outpath:
        base_out_name = os.path.splitext(os.path.join(outpath, os.path.basename(fname)))[0]
    else:
        base_out_name = os.path.splitext(fname)[0]

    out_log = open(base_out_name + '_log.txt', 'w')
    out_log.write('Filename: %s\n' % (fname, ))
    out_log.write('Used parameters: %s\n' % (args.items(), ))

    deeplc_path = args['deeplc']
    if deeplc_path:

        # from deeplc import DeepLC
        logging.getLogger('deeplc').setLevel(logging.ERROR)

    # deeplc_model_path = args['deeplc_model_path']
    # deeplc_model_path = deeplc_model_path.strip()

    # if len(deeplc_model_path) > 0:
    #     if deeplc_model_path.endswith('.hdf5'):
    #         path_model = deeplc_model_path
    #     else:
    #         path_model = [os.path.join(deeplc_model_path,f) for f in os.listdir(deeplc_model_path) if f.endswith(".hdf5")]

    # else:
    #     path_model = None

    # if args['deeplc_library']:

    #     path_to_lib = args['deeplc_library']
    #     if not os.path.isfile(path_to_lib):
    #         lib_file = open(path_to_lib, 'w')
    #         lib_file.close()
    #     write_library = True

    # else:
    #     path_to_lib = None
    #     write_library = False



    calib_path = args['pl']
    calib_path = calib_path.strip()

    # if calib_path and args['ts']:
    #     args['ts'] = 0
    #     logger.info('Two-stage RT prediction does not work with list of MS/MS identified peptides...')

    args['enzyme'] = utils.get_enzyme(args['e'])


    prefix = args['prefix']
    if args['semi'] == 2:
        protsN, pept_prot, ml_correction = utils.get_prot_pept_map_semi2(args)
    else:
        protsN, pept_prot, ml_correction = utils.get_prot_pept_map(args)

    kwargs, df_features = prepare_peptide_processor(fname_orig, args)
    logger.info('Running the search ...')
    out_log.write('Number of features: %d\n' % (len(df_features), ))

    resdict = get_resdict(pept_prot, **kwargs)

    aa_to_psi = kwargs['aa_to_psi']

    if args['mc'] > 0:
        resdict['mc'] = np.array([parser.num_sites(z, args['enzyme']) for z in resdict['seqs']])

    isdecoy = lambda x: x[0].startswith(prefix)
    isdecoy_key = lambda x: x.startswith(prefix)
    escore = lambda x: -x[1]

    # e_ind = resdict['mods'] == 0
    # resdict2 = filter_results(resdict, e_ind)

    mods = resdict['mods']
    if not np.any(mods):
        resdict2 = resdict.copy()
    else:
        e_ind = np.flatnonzero(mods == 0)
        resdict2 = filter_results(resdict, e_ind)


    if args['mc'] > 0:
        e_ind = resdict2['mc'] == 0
        resdict2 = filter_results(resdict2, e_ind)


    if args['ci'] == 0:
        best_isotopes_calibration = get_best_calibration_thresholds(args, resdict2, Is, pept_prot, protsN, isdecoy_key, prefix, escore, isdecoy)
    else:
        best_isotopes_calibration = args['ci']

    logger.info('Intensity threshold selected for mass calibration = %d', best_isotopes_calibration)

    e_ind = np.array([Is[iorig] for iorig in resdict2['iorig']]) >= best_isotopes_calibration
    resdict3 = filter_results(resdict2, e_ind)

    p1 = set(resdict3['seqs'])

    if len(p1):

        # Calculate basic protein scores including homologues
        prots_spc, p = calc_protein_scores(p1, pept_prot, protsN, isdecoy_key, prefix, best_base_results=False, p=False)
        # Calculate basic protein scores excluding homologues
        prots_spc, p = calc_protein_scores(p1, pept_prot, protsN, isdecoy_key, prefix, best_base_results=prots_spc, p=p)



        filtered_prots = aux.filter(prots_spc.items(), fdr=0.05, key=escore, is_decoy=isdecoy, remove_decoy=True, formula=1,
                                    full_output=True)

        identified_proteins = 0

        for x in filtered_prots:
            identified_proteins += 1
        logger.info('Stage 0 search: identified proteins = %d', identified_proteins)
        if identified_proteins <= 25:
            logger.info('Low number of identified proteins, using first 25 top scored proteins for calibration...')
            filtered_prots = sorted(prots_spc.items(), key=lambda x: -x[1])[:25]

        logger.info('Running mass recalibration...')

        iorig = resdict['iorig']
        df1 = pd.DataFrame({
            'mass diff': resdict['md'],
            # 'mc': resdict['mc'] if args['mc'] > 0 else 0,
            'iorig': iorig,
            'seqs': resdict['seqs'],
            # 'mods': resdict['mods'],
            # 'nIsotopes': Isotopes[iorig],
            # 'nScans': Scans[iorig],
            'Is': Is[iorig],
        })
        if args['mc'] > 0:
            df1['mc'] = resdict['mc']

        true_seqs = set()
        true_prots = set(x[0] for x in filtered_prots)
        for pep, proteins in pept_prot.items():
            if any(protein in true_prots for protein in proteins):
                true_seqs.add(pep)

        # df1['top_peps'] = (df1['mc'] == 0) & (df1['seqs'].apply(lambda x: x in true_seqs) & (df1['Is'] >= best_isotopes_calibration))
        # df1['top_peps'] = (df1['mc'] == 0) & (df1['seqs'].apply(lambda x: x in true_seqs) & (df1['Is'] >= best_isotopes_calibration) & (df1['Is'] == df1.groupby('seqs')['Is'].transform('max')))
        if args['mc'] > 0:
            initial_mask = (df1['mc'] == 0) & (df1['seqs'].isin(true_seqs)) & (df1['Is'] >= best_isotopes_calibration)
        else:
            initial_mask = (df1['seqs'].isin(true_seqs)) & (df1['Is'] >= best_isotopes_calibration)

        df1['top_peps'] = False
        sub = df1.loc[initial_mask]
        df1.loc[initial_mask, 'top_peps'] = (sub['Is'] == sub.groupby('seqs')['Is'].transform('max'))

        mass_calib_arg = args['mcalib']

        assert mass_calib_arg in [0, 1, 2]

        if mass_calib_arg:


            df1['RT'] = rts[df1['iorig'].values]


            if mass_calib_arg == 2:
                df1['im'] = imraw[df1['iorig'].values]
            elif mass_calib_arg == 1:
                df1['im'] = 0

            im_set = set(df1['im'].unique())
            if len(im_set) <= 5:
                df1['im_qcut'] = df1['im']
                for im_value in im_set:
                    idx1 = df1['im'] == im_value
                    df1.loc[idx1, 'qpreds'] = str(im_value) + pd.qcut(df1.loc[idx1, 'RT'], 5, labels=range(5)).astype(str)
            else:
                df1['im_qcut'] = pd.qcut(df1['im'], 5, labels=range(5)).astype(str)
                im_set = set(df1['im_qcut'].unique())
                for im_value in set(df1['im_qcut'].unique()):
                    idx1 = df1['im_qcut'] == im_value
                    df1.loc[idx1, 'qpreds'] = str(im_value) + pd.qcut(df1.loc[idx1, 'RT'], 5, labels=range(5)).astype(str)

            cor_dict = df1[df1['top_peps']].groupby('qpreds')['mass diff'].median().to_dict()

            rt_q_list = list(range(5))
            for im_value in im_set:
                for rt_q in rt_q_list:
                    lbl_cur = str(im_value) + str(rt_q)
                    if lbl_cur not in cor_dict:

                        best_diff = 1e6
                        best_val = 0
                        for rt_q2 in rt_q_list:
                            cur_diff = abs(rt_q - rt_q2)
                            if cur_diff != 0:
                                lbl_cur2 = str(im_value) + str(rt_q2)
                                if lbl_cur2 in cor_dict:
                                    if cur_diff < best_diff:
                                        best_diff = cur_diff
                                        best_val = cor_dict[lbl_cur2]

                        cor_dict[lbl_cur] = best_val

            df1['mass diff q median'] = df1['qpreds'].map(cor_dict)#df1['qpreds'].apply(lambda x: cor_dict[x])
            df1['mass diff corrected'] = df1['mass diff'] - df1['mass diff q median']
            median_tmp_shift = 0

        else:
            median_tmp_shift = 0
            # df1['qpreds'] = 0
            # df1['mass diff q median'] = 0
            df1['mass diff corrected'] = df1['mass diff']# - median_tmp_shift


        if args['md_correction'] == 'Orbi':
            logger.debug('Using Orbi mass error correction. All errors are normalized to 600 m/z value...')
            df1['mzraw'] = mzraw[df1['iorig'].values]
            df1['mass diff corrected'] = df1['mass diff corrected'] / np.sqrt(df1['mzraw']) * np.sqrt(600)
        
        elif args['md_correction'] == 'Icr':
            logger.debug('Using Icr mass error correction. All errors are normalized to 600 m/z value...')
            df1['mzraw'] = mzraw[df1['iorig'].values]
            df1['mass diff corrected'] = df1['mass diff corrected'] / df1['mzraw'] * 600
        else:
            pass


        mass_left = args['ptol']
        mass_right = args['ptol']

        try:
            mass_shift_cor, mass_sigma_cor, covvalue_cor = calibrate_mass(0.001, mass_left, mass_right, df1[df1['top_peps']]['mass diff corrected'])
        except:
            mass_shift_cor, mass_sigma_cor, covvalue_cor = calibrate_mass(0.01, mass_left, mass_right, df1[df1['top_peps']]['mass diff corrected'])

        if mass_calib_arg:


            
            try:
                mass_shift, mass_sigma, covvalue = calibrate_mass(0.001, mass_left, mass_right, df1[df1['top_peps']]['mass diff'])
            except:
                mass_shift, mass_sigma, covvalue = calibrate_mass(0.01, mass_left, mass_right, df1[df1['top_peps']]['mass diff'])

            logger.info('Uncalibrated mass shift: %.3f ppm', mass_shift)
            logger.info('Uncalibrated mass sigma: %.3f ppm', mass_sigma)

        logger.info('Estimated mass shift: %.3f ppm', mass_shift_cor)
        logger.info('Estimated mass sigma: %.3f ppm', mass_sigma_cor)

        mass_shift_cor = mass_shift_cor + median_tmp_shift

        out_log.write('Estimated mass shift: %.3f ppm\n' % (mass_shift_cor, ))
        out_log.write('Estimated mass sigma: %.3f ppm\n' % (mass_sigma_cor, ))

        resdict['md'] = df1['mass diff corrected'].values

        mass_shift = mass_shift_cor
        mass_sigma = mass_sigma_cor

        e_all = abs(resdict['md'] - mass_shift) / (mass_sigma)


        if args['m_off']:
            pass
        else:
            r = 3.0
            e_ind = e_all <= r
            resdict = filter_results(resdict, e_ind)



        def get_arrays_for_RT_calibration(resdict, mass_shift, mass_sigma, pept_prot, protsN, isdecoy_key, prefix, escore, isdecoy, calib_path, args, resdictXXX=False):

            if resdictXXX is not False:
                e_all = abs(resdictXXX['md'] - mass_shift) / (mass_sigma)
                e_ind = e_all <= 3.0
                resdict2 = filter_results(resdictXXX, e_ind)
            else:
                e_all = abs(resdict['md'] - mass_shift) / (mass_sigma)
                e_ind = e_all <= 3.0
                resdict2 = filter_results(resdict, e_ind)

            if args['mc'] > 0:
                e_ind = resdict2['mc'] == 0
                resdict2 = filter_results(resdict2, e_ind)

            mods = resdict2['mods']
            if np.any(mods):
                e_ind = np.flatnonzero(mods == 0)
                resdict2 = filter_results(resdict2, e_ind)


            if args['ci'] == 0:
                best_isotopes_calibration = get_best_calibration_thresholds(args, resdict2, Is, pept_prot, protsN, isdecoy_key, prefix, escore, isdecoy)
            else:
                best_isotopes_calibration = args['ci']
            

            e_ind = np.array([Is[iorig] for iorig in resdict2['iorig']]) >= best_isotopes_calibration
            resdict2 = filter_results(resdict2, e_ind)

            logger.info('Intensity threshold selected for RT calibration = %d', best_isotopes_calibration)

            p1 = set(resdict2['seqs'])


            # Calculate basic protein scores including homologues
            prots_spc, p = calc_protein_scores(p1, pept_prot, protsN, isdecoy_key, prefix, best_base_results=False, p=False)
            # Calculate basic protein scores excluding homologues
            prots_spc, p = calc_protein_scores(p1, pept_prot, protsN, isdecoy_key, prefix, best_base_results=prots_spc, p=p)

            filtered_prots = aux.filter(prots_spc.items(), fdr=0.05, key=escore, is_decoy=isdecoy, remove_decoy=True, formula=1,
                                        full_output=True)

            identified_proteins = 0

            for x in filtered_prots:
                identified_proteins += 1
            if resdictXXX is not False:
                logger.info('Stage 1.5 search: identified proteins = %d', identified_proteins)
            else:
                logger.info('Stage 1 search: identified proteins = %d', identified_proteins)
            if identified_proteins <= 25:
                logger.info('Low number of identified proteins, using first 25 top scored proteins for calibration...')
                filtered_prots = sorted(prots_spc.items(), key=lambda x: -x[1])[:25]



            # Is_local = Is[resdict2['iorig']]
            # e_ind = Is_local >= best_isotopes_calibration
            # resdict2 = filter_results(resdict2, e_ind)


            # if args['mc'] > 0:
            #     e_ind = resdict2['mc'] == 0
            #     resdict2 = filter_results(resdict2, e_ind)

            # mods = resdict2['mods']
            # if np.any(mods):
            #     e_ind = np.flatnonzero(mods == 0)
            #     resdict2 = filter_results(resdict2, e_ind)
            
            if resdictXXX is not False:
                e_all = abs(resdict['md'] - mass_shift) / (mass_sigma)
                e_ind = e_all <= 3.0
                resdict2 = filter_results(resdict, e_ind)

                if args['mc'] > 0:
                    e_ind = resdict2['mc'] == 0
                    resdict2 = filter_results(resdict2, e_ind)

                mods = resdict2['mods']
                if np.any(mods):
                    e_ind = np.flatnonzero(mods == 0)
                    resdict2 = filter_results(resdict2, e_ind)
            

                e_ind = np.array([Is[iorig] for iorig in resdict2['iorig']]) >= best_isotopes_calibration
                resdict2 = filter_results(resdict2, e_ind)

            prot_rank = {x[0]: idx for idx, x in enumerate(filtered_prots)}
            true_prots = set(prot_rank.keys())
            pep_best_rank = {}
            for pep in set(resdict2['seqs']):
                ranks = [prot_rank[p] for p in pept_prot[pep] if p in true_prots]
                if ranks:
                    pep_best_rank[pep] = min(ranks)
            e_ind = np.fromiter(
                (s in pep_best_rank for s in resdict2['seqs']),
                dtype=bool,
                count=len(resdict2['seqs'])
            )
            resdict2_RT = filter_results(resdict2, e_ind)

            true_md = np.abs((resdict2_RT['md'] - mass_shift) / mass_sigma)
            resdict2_RT = filter_results(resdict2_RT, true_md <= 2)

            true_ids = resdict2_RT['iorig']
            true_seqs = resdict2_RT['seqs']
            true_rt = rts[true_ids]
            true_I = Is[true_ids]

            true_prot_rank = np.fromiter(
                (pep_best_rank[s] for s in true_seqs),
                dtype=int,
                count=len(true_seqs)
            )

            e_ind = np.lexsort((-true_I, true_prot_rank))



            true_seqs = true_seqs[e_ind]
            true_rt = true_rt[e_ind]
            true_I = true_I[e_ind]
            true_ids = true_ids[e_ind]



            true_seqs_unique = []
            true_rt_unique = []
            added_peps = set()
            added_ids_local = set()
            added_ids_map = dict()
            added_cnt = 0
            for pepseq, peprt, pepid in zip(true_seqs, true_rt, true_ids):
                if pepseq not in added_peps and pepid not in added_ids_local:
                    true_seqs_unique.append(pepseq)
                    true_rt_unique.append(peprt)
                    added_peps.add(pepseq)
                    added_ids_local.add(pepid)
                    added_ids_map[pepseq] = pepid
                    added_cnt += 1
                if added_cnt >= 2500:
                    break
            true_seqs = np.array(true_seqs_unique)
            true_rt = np.array(true_rt_unique)





            true_seqs_full_for_calibration = set(true_seqs)


            per_ind = np.random.RandomState(seed=SEED).permutation(len(true_seqs))
            true_seqs = true_seqs[per_ind]
            true_rt = true_rt[per_ind]

            best_seq = defaultdict(list)
            newseqs = []
            newRTs = []
            for seq, RT in zip(true_seqs, true_rt):
                best_seq[seq].append(RT)
            for k, v in best_seq.items():
                newseqs.append(k)
                newRTs.append(np.median(v))
            true_seqs = np.array(newseqs)
            true_rt = np.array(newRTs)

            if calib_path:
                df1 = pd.read_csv(calib_path, sep='\t')
                true_seqs = df1['peptide'].values
                true_rt = df1['RT exp'].values

                ll = len(true_seqs)
                lll = int(ll/2)
                true_seqs2 = true_seqs[lll:]
                true_rt2 = true_rt[lll:]
                true_seqs = true_seqs[:lll]
                true_rt = true_rt[:lll]

            else:

                ll = len(true_seqs)
                lll = int(ll/2)
                true_seqs2 = true_seqs[lll:]
                true_rt2 = true_rt[lll:]
                true_seqs = true_seqs[:lll]
                true_rt = true_rt[:lll]

            ns = true_seqs
            nr = true_rt
            ns2 = true_seqs2
            nr2 = true_rt2


            return ns, nr, ns2, nr2, true_seqs_full_for_calibration, added_ids_map

        ns, nr, ns2, nr2, true_seqs_full_for_calibration, added_ids_map = get_arrays_for_RT_calibration(resdict, mass_shift, mass_sigma, pept_prot, protsN, isdecoy_key, prefix, escore, isdecoy, calib_path, args, resdictXXX=False)

        if args['use_rt']:
            logger.info('Running RT prediction...')




            logger.info('First-stage peptides used for RT prediction: %d', len(ns))

            RC = achrom.get_RCs_vary_lcp(ns2, nr2, metric='mae')
            nr2_pred = np.array([achrom.calculate_RT(s, RC) for s in ns2])
            nr_pred = np.array([achrom.calculate_RT(s, RC) for s in ns])

            rt_diff_tmp = nr_pred - nr

            XRT_shift, XRT_sigma, covvalue = calibrate_RT_gaus_full(rt_diff_tmp, zero_shift=False)


            logger.debug('First-stage calibrated RT shift: %.3f min', XRT_shift)
            logger.info('First-stage calibrated RT sigma: %.3f min', XRT_sigma)

            RT_sigma = XRT_sigma
            RT_sigma_achrom = RT_sigma
            RT_shift_achrom = XRT_shift
        else:
            RT_sigma = max(rts) / 50
            RT_shift_achrom = XRT_shift

    else:
        logger.info('No matches found')
        return -1


    unique_seqs, inverse_idx = np.unique(resdict['seqs'], return_inverse=True)

    lut = np.zeros(256, dtype=np.float64)
    for k, v in RC['aa'].items():
        if len(k) == 1:
            lut[ord(k)] = v
    n = len(unique_seqs)
    lengths = np.fromiter((len(s) for s in unique_seqs), dtype=np.float64, count=n)
    unique_rts = np.fromiter(
        (lut[np.frombuffer(s.encode('ascii'), dtype=np.uint8)].sum() for s in unique_seqs),
        dtype=np.float64,
        count=n
    )
    lcp = RC.get('lcp', 0.0)
    if lcp != 0.0:
        unique_rts *= (1.0 + lcp * np.log(lengths))
    unique_rts += RC.get('const', 0.0)

    rt_achrom_diff = unique_rts[inverse_idx] - rts[resdict['iorig']]
    idx = np.abs(rt_achrom_diff - RT_shift_achrom) <= 3 * RT_sigma_achrom
    resdictXXX = filter_results(resdict, idx)
    ns, nr, ns2, nr2, true_seqs_full_for_calibration, added_ids_map = get_arrays_for_RT_calibration(resdict, mass_shift, mass_sigma, pept_prot, protsN, isdecoy_key, prefix, escore, isdecoy, calib_path, args, resdictXXX=resdictXXX)


    if args['use_rt']:
        if args['ts']:

            ns = np.array(ns)
            nr = np.array(nr)
            # idx = np.abs((rt_diff_tmp) - XRT_shift) <= 3 * XRT_sigma
            # ns = ns[idx]
            # nr = nr[idx]

            # rt_diff_tmp2 = nr2_pred - nr2
            ns2 = np.array(ns2)
            nr2 = np.array(nr2)
            # idx = np.abs((rt_diff_tmp2) - XRT_shift) <= 3 * XRT_sigma
            # ns2 = ns2[idx]
            # nr2 = nr2[idx]

            added_ids = set()
            for pepseq in ns:
                added_ids.add(added_ids_map[pepseq])

            false_seqs = []
            false_ids = []
            for false_seq, false_id in zip(resdict2['seqs'], resdict2['iorig']):
                if false_id in added_ids:
                    false_seqs.append(false_seq)
                    false_ids.append(false_id)
            false_seqs = np.array(false_seqs)
            false_ids = np.array(false_ids)
            false_rts = np.array([rts[iorig] for iorig in false_ids])

            logger.info('Second-stage peptides used for RT prediction: %d', len(ns))

            ns2 = np.array(ns2)
            nr2 = np.array(nr2)
            idx_for_sort = np.argsort(nr2)
            nr2 = nr2[idx_for_sort]
            ns2 = ns2[idx_for_sort]


            ns = np.array(ns)
            nr = np.array(nr)
            idx_for_sort = np.argsort(nr)
            nr = nr[idx_for_sort]
            ns = ns[idx_for_sort]
            trans_table = str.maketrans({aa: f"{aa}[{psi}]" for aa, psi in aa_to_psi.items()})



            XRT_shift, XRT_sigma, covvalue, rt_min_clip, rt_max_clip, rt_cor_dict, best_calib = get_best_model(deeplc_path, trans_table, ns, nr, ns2, nr2, false_seqs, true_seqs_full_for_calibration, false_ids, false_rts, args)
            if best_calib:
                calibrate_dict, rt_min_clip, rt_max_clip, model_idx = best_calib

            RT_sigma = XRT_sigma

        logger.info('Second-stage calibrated RT shift: %.3f min', XRT_shift)
        logger.info('Second-stage calibrated RT sigma: %.3f min', XRT_sigma)

        out_log.write('Calibrated RT shift: %.3f min\n' % (XRT_shift, ))
        out_log.write('Calibrated RT sigma: %.3f min\n' % (XRT_sigma, ))

        if args['deeplc']:
            out_log.write('Used DeepLC model: %d\n' % (model_idx, ))


            # logger.info('Calculating RT achrom to reduce the DeepLC predictions')
            # print(len(resdict['seqs']))

            # unique_seqs, inverse_idx = np.unique(resdict['seqs'], return_inverse=True)

            # lut = np.zeros(256, dtype=np.float64)
            # for k, v in RC['aa'].items():
            #     if len(k) == 1:
            #         lut[ord(k)] = v
            # n = len(unique_seqs)
            # lengths = np.fromiter((len(s) for s in unique_seqs), dtype=np.float64, count=n)
            # unique_rts = np.fromiter(
            #     (lut[np.frombuffer(s.encode('ascii'), dtype=np.uint8)].sum() for s in unique_seqs),
            #     dtype=np.float64,
            #     count=n
            # )
            # lcp = RC.get('lcp', 0.0)
            # if lcp != 0.0:
            #     unique_rts *= (1.0 + lcp * np.log(lengths))
            # unique_rts += RC.get('const', 0.0)

            # rt_achrom_diff = unique_rts[inverse_idx] - rts[resdict['iorig']]
            # idx = np.abs(rt_achrom_diff - RT_shift_achrom) <= 3 * RT_sigma_achrom
            # resdict = filter_results(resdict, idx)

            # print(len(resdict['seqs']))


            # logger.info('RT achrom finished')

        p1 = set(resdict['seqs'])

        n = args['nproc']



        if args['save_calib']:
            with open(base_out_name + '_calib.tsv', 'w') as output:
                output.write('peptide\tRT exp\n')
                for seq, RT in zip(ns, nr):
                    output.write('%s\t%s\n' % (seq, str(RT)))
                for seq, RT in zip(ns2, nr2):
                    output.write('%s\t%s\n' % (seq, str(RT)))


        if deeplc_path:

            pepdict = dict()


            seqs_batch = list(p1)

            df_for_check = pd.DataFrame({
                'seq': seqs_batch,
                # 'modifications': [utils.mods_for_deepLC(seq, aa_to_psi) for seq in seqs_batch],
            })


            nsx = [utils.mods_for_deepLC4(seq, trans_table) for seq in seqs_batch]
            # nsx = [utils.mods_for_deepLC4(seq, aa_to_psi) for seq in seqs_batch]

            psm_list_tmp = []
            for idx, pepseq in enumerate(nsx):
                psm_list_tmp.append(psm_utils.PSM(peptidoform=pepseq, spectrum_id=idx+1, retention_time=0))
            psms_list_check = psm_utils.PSMList(psm_list=psm_list_tmp)


            # from psm_utils import PSM, PSMList, Peptidoform
            # psms_list_check = PSMList(
            #     psm_list=[
            #         PSM.model_construct(peptidoform=Peptidoform(pepseq))
            #         for pepseq in nsx
            #     ]
            # )



            preds_all_check = deeplc.predict(psms_list_check, return_matrix=True)

            calibrate_dict, rt_min_clip, rt_max_clip, model_idx = best_calib
            preds2_check = preds_all_check[:, model_idx]
            preds3 = utils.calibration_core2(preds2_check, calibrate_dict)
            preds3 = preds3.clip(rt_min_clip, rt_max_clip)


            df_for_check['pr'] =  preds3


            if args['rd_correction'] == 1:
                df_for_check['plen'] = df_for_check['seq'].apply(lambda x: len(x))
                df_for_check['pr'] = df_for_check.apply(lambda x: x['pr'] - rt_cor_dict[x['plen']], axis=1)


            # pepdict_batch = df_for_check.set_index('seq')['pr'].to_dict()



            # pepdict.update(pepdict_batch)

            pepdict.update(zip(df_for_check['seq'].to_numpy(), df_for_check['pr'].to_numpy()))



        else:


            qin = list(p1)
            qout = []
            pepdict = worker_RT(qin, qout, 0, 1, RC, False, False, True)

        # rt_pred = np.array([pepdict[s] for s in resdict['seqs']])
        seqs = resdict['seqs']
        rt_pred = np.fromiter(map(pepdict.__getitem__, seqs), dtype=np.float64, count=len(seqs))

        logger.info('RT range for detected peptides: %.2f - %.2f', rt_min_clip, rt_max_clip)
        rt_pred = rt_pred.clip(rt_min_clip, rt_max_clip)


        # rt_diff = np.array([rts[iorig] for iorig in resdict['iorig']]) - rt_pred
        # rt_diff = rt_pred - np.array([rts[iorig] for iorig in resdict['iorig']]) - XRT_shift
        rt_diff = rt_pred - rts[resdict['iorig']] - XRT_shift
        # rt_diff = resdict['rt'] - rt_pred

        # e_all = (rt_diff) ** 2 / (RT_sigma ** 2)
        # r = 9.0
        # e_ind = e_all <= r

        e_ind = np.abs(rt_diff / RT_sigma) <= 3.0

        resdict = filter_results(resdict, e_ind)
        rt_diff = rt_diff[e_ind]
        rt_pred = rt_pred[e_ind]



        # rt_diff = (rt_pred - np.array([rts[iorig] for iorig in resdict['iorig']]) - XRT_shift) / RT_sigma


        logger.info('RT prediction was finished')



    else:
        rt_diff = np.zeros(len(resdict['iorig']))

    # def score_sulfur2(x):
    #     if x['Isotopes'] <= 2:
    #         return 0
    #     else:
    #         if x['c_MC'] > 0 and x['Sulfur.Signal'] > 0:
    #             return 2
    #         elif x['c_MC'] > 0 and x['Sulfur.Signal'] == 0:
    #             return -1
    #         elif x['c_MC'] == 0 and x['Sulfur.Signal'] == 0:
    #             return 1
    #         elif x['c_MC'] == 0 and x['Sulfur.Signal'] == 1:
    #             return -2
        
    # if args['use_sulfur']:

    #     c_MC_array = np.array([s.count('M') + s.count('C') for s in resdict['seqs']])
    #     Isotopes_array = np.array([Isotopes[iorig] for iorig in resdict['iorig']])
    #     sulfur_array = np.array([int(float(sulfurraw[iorig].split(';')[0])) for iorig in resdict['iorig']])
        
    #     print('???', len(resdict['iorig']))
    #     e_ind1 = Isotopes_array <= 2
    #     e_ind2 = (sulfur_array.clip(0, 1) == c_MC_array.clip(0, 1))
    #     e_ind = np.logical_or.reduce([e_ind1, e_ind2])
    #     resdict = filter_results(resdict, e_ind)
    #     rt_diff = rt_diff[e_ind]model_idx
    #     if args['use_rt']:
    #         rt_pred = rt_pred[e_ind]
    #     print('???', len(resdict['iorig']))

        # sulfur_columns_names = ['Sulfur.Signal', ]
        # one_sample = sulfurraw[0].split(';')
        # if len(one_sample) > 1:
        #     for idx, _ in enumerate(one_sample[1:]):
        #         sulfur_columns_names.append('Sulfur.feature_%d' % (idx + 2, ) )

        # df1[sulfur_columns_names] = [z.split(';') for z in sulfurraw[df1['iorig'].values]]
        # for cc in sulfur_columns_names:
        #     df1[cc] = df1[cc].astype(float)

        # # df1['Sulfur.Signal'] = sulfurraw[df1['iorig'].values]
        # df1['c_MC'] = ((df1['peptide'].apply(lambda x: x.count('C') + x.count('M'))) > 0).astype(int)
        # df1['sulfur_score'] = df1.apply(score_sulfur, axis=1)




    with open(base_out_name + '_protsN.tsv', 'w') as output:
        output.write('dbname\ttheor peptides\n')
        for k, v in protsN.items():
            output.write('\t'.join((k, str(v))) + '\n')

    with open(base_out_name + '_PFMs.tsv', 'w') as output:
        output.write('sequence\tmass diff\tRT diff\tpeak_id\tIntensity\tIntensitySum\tnScans\tnIsotopes\tproteins\tm/z\tRT\taveragineCorr\tcharge\tion_mobility\n')
        for seq, md, rtd, iorig in zip(resdict['seqs'], resdict['md'], rt_diff, resdict['iorig']):
            peak_id = ids[iorig]
            I = Is[iorig]
            Isum = Isums[iorig]
            nScans = Scans[iorig]
            nIsotopes = Isotopes[iorig]
            mzr = mzraw[iorig]
            rtr = rts[iorig]
            av = avraw[iorig]
            ch = charges[iorig]
            im = imraw[iorig]
            output.write('\t'.join((seq, str(md), str(rtd), str(peak_id), str(I), str(Isum), str(nScans), str(nIsotopes), ';'.join(pept_prot[seq]), str(mzr), str(rtr), str(av), str(ch), str(im))) + '\n')

    mass_diff = (resdict['md'] - mass_shift) / (mass_sigma)

    ## Will it override the settings provided in args? :k
    prefix = args['prefix']#'DECOY_'
    isdecoy = lambda x: x[0].startswith(prefix)
    isdecoy_key = lambda x: x.startswith(prefix)
    escore = lambda x: -x[1]

    param_grid = {
        'boosting_type': ['gbdt', ],
        # 'num_leaves': list(range(10, 1000)),
        # 'num_leaves': list(range(5, 500)),
        'num_leaves': [5, 20, 50, 100, 500],
        # 'learning_rate': list(np.logspace(np.log10(0.001), np.log10(0.3), base = 10, num = 1000)),
        'learning_rate': [0.001, 0.005, 0.01, 0.05, 0.1, 0.3],
        # 'min_child_samples': list(range(1, 1000, 5)),
        'min_child_samples': [5, 20, 50, 100],
        # 'reg_alpha': list(np.linspace(0, 1)),
        'reg_alpha': [0.05, 0.2, 0.5, 0.8, 1.0],
        # 'reg_lambda': list(np.linspace(0, 1)),
        'reg_lambda': [0.05, 0.2, 0.5, 0.8, 1.0],
        # 'colsample_bytree': list(np.linspace(0.01, 1, 100)),
        'colsample_bytree': [0.05, 0.2, 0.5, 0.8, 1.0],
        # 'subsample': list(np.linspace(0.01, 1, 100)),
        'subsample': [0.05, 0.2, 0.5, 0.8, 1.0],
        'is_unbalance': [True, False],
        'metric': ['rmse', ],
        'verbose': [-1, ],
        'num_threads': [args['nproc'], ],
        # 'use_quantized_grad': [True, ]
    }

    def get_X_array(df, feature_columns):
        return df.loc[:, feature_columns].values

    def get_Y_array_pfms(df):
        return df.loc[:, 'decoy'].values

    def get_features_pfms(dataframe):
        feature_columns = dataframe.columns
        columns_to_remove = []
        banned_features = {
            'iorig',
            'ids',
            'seqs',
            'decoy',
            'preds',
            'av',
            'Is',
            # 'Scans',
            'proteins',
            'peptide',
            'md',
            'qpreds',
            'decoy1',
            'decoy2',
            'top_25_targets',
            'i_matched_out',
            'best_spectrum_id',
            'G',
        }

        for feature in feature_columns:
            if feature in banned_features:
                columns_to_remove.append(feature)
        feature_columns = feature_columns.drop(columns_to_remove)
        return feature_columns

    def objective_pfms(df, hyperparameters, iteration, threshold=0):
        """Objective function for grid and random search. Returns
        the cross validation score from a set of hyperparameters."""

        all_res = []

        for group_val in range(3):

            mask = df['G'] == group_val
            test_df = df[mask]
            test_ids = set(test_df['ids'])
            train_df = df[(~mask) & (df['ids'].apply(lambda x: x not in test_ids))]



            feature_columns = get_features_pfms(df)
            model = get_cat_model_final_pfms(train_df[~train_df['decoy2']], hyperparameters, feature_columns)

            df.loc[mask, 'preds'] = model.predict(get_X_array(df.loc[mask, :], feature_columns))

            test_df = df[mask]

            fpr, tpr, thresholds = metrics.roc_curve(get_Y_array_pfms(test_df[~test_df['decoy2']]), test_df[~test_df['decoy2']]['preds'])
            shr_v = metrics.auc(fpr, tpr)

            all_res.append(shr_v)

            if shr_v < threshold:
                all_res = [0, ]
                break

        shr_v = np.mean(all_res)

        return np.array([shr_v, hyperparameters, iteration, all_res], dtype=object)

    def random_search_pfms(df, param_grid, out_file, max_evals):
        """Random search for hyperparameter optimization.
        Writes result of search to csv file every search iteration."""

        threshold = 0



        # Dataframe for results
        results = pd.DataFrame(columns = ['sharpe', 'params', 'iteration', 'all_res'],
                                    index = list(range(max_evals)))
        for i in range(max_evals):

            # Choose random hyperparameters
            random_params = {k: np.random.RandomState().choice(v, 1)[0] for k, v in param_grid.items()}
            for k in random_params.keys():
                if type(random_params[k]) == np.str_:
                    random_params[k] = str(random_params[k])
                elif type(random_params[k]) == np.int64:
                    random_params[k] = int(random_params[k])
                elif type(random_params[k]) == np.float64:
                    random_params[k] = float(random_params[k])
                elif type(random_params[k]) == np.bool_:
                    random_params[k] = bool(random_params[k])

            # Evaluate randomly selected hyperparameters
            eval_results = objective_pfms(df, random_params, i, threshold)
            results.loc[i, :] = eval_results

            threshold = max(threshold, np.mean(eval_results[3]) - 3 * np.std(eval_results[3]))

            # open connection (append option) and write results
            of_connection = open(out_file, 'a')
            writer = csv.writer(of_connection)
            writer.writerow(eval_results)
            of_connection.close()

        # Sort with best score on top
        results.sort_values('sharpe', ascending = False, inplace = True)
        results.reset_index(inplace = True)

        return results



    def get_cat_model_pfms(df, hyperparameters, feature_columns, train, test):
        feature_columns = list(feature_columns)
        dtrain = lgb.Dataset(get_X_array(train, feature_columns), get_Y_array_pfms(train), feature_name=feature_columns, free_raw_data=False)
        dvalid = lgb.Dataset(get_X_array(test, feature_columns), get_Y_array_pfms(test), feature_name=feature_columns, free_raw_data=False)
        np.random.seed(SEED)
        evals_result = {}
        model = lgb.train(hyperparameters, dtrain, num_boost_round=500, valid_sets=(dvalid,), valid_names=('valid',), verbose_eval=False,
                    early_stopping_rounds=10, evals_result=evals_result)
        return model

    def get_cat_model_final_pfms(df, hyperparameters, feature_columns):
        feature_columns = list(feature_columns)
        train = df
        dtrain = lgb.Dataset(get_X_array(train, feature_columns), get_Y_array_pfms(train), feature_name=feature_columns, free_raw_data=False)
        np.random.seed(SEED)
        model = lgb.train(hyperparameters, dtrain, num_boost_round=100)

        return model


    logger.info('Prepare ML features')

    df1 = pd.DataFrame()
    for k in resdict.keys():
        df1[k] = resdict[k]

    df1['ids'] = ids[df1['iorig'].values]
    df1['Is'] = Is[df1['iorig'].values]
    df1['Scans'] = Scans[df1['iorig'].values]
    df1['Isotopes'] = Isotopes[df1['iorig'].values]
    df1['mzraw'] = mzraw[df1['iorig'].values]
    df1['nmasses'] = nmasses[df1['iorig'].values]
    df1['rt'] = rts[df1['iorig'].values]
    df1['av'] = avraw[df1['iorig'].values]
    df1['ch'] = charges[df1['iorig'].values]
    df1['im'] = imraw[df1['iorig'].values]

    df1['mass_diff'] = mass_diff
    df1['rt_diff'] = rt_diff
    df1['decoy'] = df1['seqs'].apply(lambda x: all(z.startswith(prefix) for z in pept_prot[x]))

    df1['peptide'] = df1['seqs']
    # mass_dict = {}
    # pI_dict = {}
    # charge_dict = {}
    # for pep in set(df1['peptide']):
    #     try:
    #         mass_dict[pep] = mass.fast_mass2(pep)
    #         pI_dict[pep] = electrochem.pI(pep)
    #         charge_dict[pep] = electrochem.charge(pep, pH=7.0)
    #     except:
    #         mass_dict[pep] = 0
    #         pI_dict[pep] = 0
    #         charge_dict[pep] = 0

    df1['plen'] = df1['peptide'].apply(lambda z: len(z))


    # df1['mass'] = df1['peptide'].apply(lambda x: mass_dict[x])
    # df1['pI'] = df1['peptide'].apply(lambda x: pI_dict[x])
    # df1['charge_theor'] = df1['peptide'].apply(lambda x: charge_dict[x])

    for aa in mass.std_aa_mass:
        df1['c_%s' % (aa, )] = df1['peptide'].apply(lambda x: x.count(aa))
    df1['c_DP'] = df1['peptide'].apply(lambda x: x.count('DP'))
    df1['c_KP'] = df1['peptide'].apply(lambda x: x.count('KP'))
    df1['c_RP'] = df1['peptide'].apply(lambda x: x.count('RP'))

    def score_sulfur(x):
        if x['Isotopes'] <= 2:
            return 0
        else:
            if x['c_MC'] > 0 and x['Sulfur.Signal'] > 0:
                return 2
            elif x['c_MC'] > 0 and x['Sulfur.Signal'] == 0:
                return -1
            elif x['c_MC'] == 0 and x['Sulfur.Signal'] == 0:
                return 1
            elif x['c_MC'] == 0 and x['Sulfur.Signal'] == 1:
                return -2
        
    if args['use_sulfur']:

        sulfur_columns_names = ['Sulfur.Signal', ]
        one_sample = sulfurraw[0].split(';')
        if len(one_sample) > 1:
            for idx, _ in enumerate(one_sample[1:]):
                sulfur_columns_names.append('Sulfur.feature_%d' % (idx + 2, ) )

        df1[sulfur_columns_names] = [z.split(';') for z in sulfurraw[df1['iorig'].values]]
        for cc in sulfur_columns_names:
            df1[cc] = df1[cc].astype(float)

        # df1['Sulfur.Signal'] = sulfurraw[df1['iorig'].values]
        df1['c_MC'] = ((df1['peptide'].apply(lambda x: x.count('C') + x.count('M'))) > 0).astype(int)
        df1['sulfur_score'] = df1.apply(score_sulfur, axis=1)


    df1['rt_diff_abs'] = df1['rt_diff'].abs()
    df1['rt_diff_abs_pdiff'] = df1['rt_diff_abs'] - df1.groupby('ids')['rt_diff_abs'].transform('median')
    df1['rt_diff_abs_prank'] = df1.groupby('ids')['rt_diff_abs'].transform('rank')
    df1['rt_diff_abs_pnorm'] = df1['rt_diff_abs'] / (df1.groupby('ids')['rt_diff_abs'].transform('sum') + 1e-2)

    df1['mass_diff_abs'] = df1['mass_diff'].abs()
    df1['mass_diff_abs_pdiff'] = df1['mass_diff_abs'] - df1.groupby('ids')['mass_diff_abs'].transform('median')
    df1['mass_diff_abs_pnorm'] = df1['mass_diff_abs'] / (df1.groupby('ids')['mass_diff_abs'].transform('sum') + 1e-2)

    df1['id_count'] = df1.groupby('ids')['mass_diff'].transform('count')



    # Use MS2 information
    if args['ms2mzml']:
        from pyteomics import mzml, mgf
        from identipy import utils as ms2utils
        from identipy.cutils import RNHS3_fast_basic as score_fast_basic
        from identipy.scoring import RNHS
        from ms1searchpy import utils as ms1utils

        class MS1OnlyMzML(mzml.MzML): 
            _default_iter_path = '//spectrum[./*[local-name()="cvParam" and @name="ms level" and @value="1"]]' 
            _use_index = False 
            _iterative = False

        options_for_ms2 = {
            'maxpeaks': 500000,
            'minpeaks': 2,
            # 'dynrange': 1000,
            'dynrange': 1000000,
            # 'dynrange': 17,
            'acc': args['acc_frag'],
            'acc_frag': args['acc_frag'],
            'tags': None,
            'deisotope': None,
            'min_mz': 100,
            'maxcharge': None,
            'mincharge': None,
            'min_ucharge': 1,
            'max_ucharge': 1,
            'nterm_mass': 1.007825,
            'cterm_mass': 17.002735,
            'min_matched': 2,
            'acc_frag_ppm': False,
            'glyco': None,
            'remove_precursor': False,
        }




        def get_msms_output_results(df1, msms_rt_sorted, all_msms_int, iso_down_int, iso_up_int, iso_down, iso_up, shift, calibrate_fragments=False, n=1):

            index_out = []

            hyperscore_out = []
            hyperscore3_out = []
            rt_shift_out = []
            pep_count_msms_out = []
            match_out = []
            i_matched_out = []
            fragments_ppm_out = []
            iar_out = []
            s_id_out = []

            theor_dict = dict()
            hyper_res = dict()


            logger.info('Processing fragment spectra...')

            all_peps = set(df1['peptide'])
            pep_to_mass_dict = dict()
            for seqm in all_peps:
                m_theor = ms2utils.custom_mass(seqm, aa_mass=kwargs['aa_mass'], nterm_mass = options_for_ms2['nterm_mass'],
                                                                                        cterm_mass = options_for_ms2['cterm_mass'])
                pep_to_mass_dict[seqm] = m_theor

            df1_small = df1[['peptide', 'mzraw', 'rt']].copy()
            df1_small['m_theor'] = df1_small['peptide'].apply(lambda x: pep_to_mass_dict[x])

            # if calibrate_fragments:
            #     n = 1


            # if n == 1 or os.name == 'nt':
            qin = []
            qout = []


            for df_index, seqm, m_theor, mz, rt in zip(df1_small.index.values, df1_small['peptide'].values, df1_small['m_theor'].values, df1_small['mzraw'].values, df1_small['rt'].values):

                qin.append((df_index, seqm, m_theor, mz, rt))

            qout = worker_for_msms(qin, qout, msms_rt_sorted, all_msms_int, iso_down_int, iso_up_int, iso_down, iso_up, shift, True, calibrate_fragments)

            for index_out_local, hyperscore_out_local, hyperscore3_out_local, rt_shift_out_local, pep_count_msms_out_local, match_out_local, i_matched_out_local, fragments_ppm_out_local, iar_out_local, s_id_out_local in qout:
                index_out.extend(index_out_local)
                hyperscore_out.extend(hyperscore_out_local)
                hyperscore3_out.extend(hyperscore3_out_local)
                rt_shift_out.extend(rt_shift_out_local)
                pep_count_msms_out.extend(pep_count_msms_out_local)
                match_out.extend(match_out_local)
                i_matched_out.extend(i_matched_out_local)
                fragments_ppm_out.extend(fragments_ppm_out_local)
                iar_out.extend(iar_out_local)
                s_id_out.extend(s_id_out_local)

            # else:
            #     qin = Queue()
            #     qout = Queue()

            #     for df_index, seqm, m_theor, mz, rt in zip(df1_small.index.values, df1_small['peptide'].values, df1_small['m_theor'].values, df1_small['mzraw'].values, df1_small['rt'].values):

            #         qin.put((df_index, seqm, m_theor, mz, rt))

            #     for _ in range(n):
            #         qin.put(None)

            #     procs = []
            #     for proc_num in range(n):
            #         p = Process(target=worker_for_msms, args=(qin, qout, msms_rt_sorted, all_msms_int, iso_down_int, iso_up_int, iso_down, iso_up, shift, False, calibrate_fragments))
            #         p.start()
            #         procs.append(p)

            #     for _ in range(n):
            #         for item in iter(qout.get, None):

            #             index_out_local, hyperscore_out_local, hyperscore3_out_local, rt_shift_out_local, pep_count_msms_out_local, match_out_local, i_matched_out_local, fragments_ppm_out_local, iar_out_local, s_id_out_local = item
            #             index_out.extend(index_out_local)
            #             hyperscore_out.extend(hyperscore_out_local)
            #             hyperscore3_out.extend(hyperscore3_out_local)
            #             rt_shift_out.extend(rt_shift_out_local)
            #             pep_count_msms_out.extend(pep_count_msms_out_local)
            #             match_out.extend(match_out_local)
            #             i_matched_out.extend(i_matched_out_local)
            #             fragments_ppm_out.extend(fragments_ppm_out_local)
            #             iar_out.extend(iar_out_local)
            #             s_id_out.extend(s_id_out_local)
                        
            #     for p in procs:
            #         p.join()


            index_out = np.array(index_out)
            hyperscore_out = np.array(hyperscore_out)
            hyperscore3_out = np.array(hyperscore3_out)
            rt_shift_out = np.array(rt_shift_out)
            pep_count_msms_out = np.array(pep_count_msms_out)
            match_out = np.array(match_out)
            i_matched_out = np.asarray(i_matched_out, dtype="object")
            s_id_out = np.array(s_id_out)

            idx_sort = np.argsort(index_out)

            hyperscore_out = list(hyperscore_out[idx_sort])
            hyperscore3_out = list(hyperscore3_out[idx_sort])
            rt_shift_out = list(rt_shift_out[idx_sort])
            pep_count_msms_out = list(pep_count_msms_out[idx_sort])
            match_out = list(match_out[idx_sort])
            i_matched_out = list(i_matched_out[idx_sort])
            s_id_out = list(s_id_out[idx_sort])

            return hyperscore_out, hyperscore3_out, rt_shift_out, pep_count_msms_out, match_out, i_matched_out, fragments_ppm_out, iar_out, s_id_out




        def worker_for_msms(qin, qout, msms_rt_sorted, all_msms_int, iso_down_int, iso_up_int, iso_down, iso_up, shift, win_sys=False, calibrate_fragments=False):

            theor_dict = dict()
            hyper_res = dict()

            index_out_local = []
            hyperscore_out_local = []
            hyperscore3_out_local = []
            rt_shift_out_local = []
            pep_count_msms_out_local = []
            match_out_local = []
            i_matched_out_local = []
            fragments_ppm_out_local = []
            iar_out_local = []
            s_id_out_local = []



            for item in (iter(qin.get, None) if not win_sys else qin):
                df_index, seqm, m_theor, mz, rt = item

                mz_int = int(mz)
                # iso_range = list(range(mz_int - iso_down_int - 2, mz_int + iso_up_int + 2, 1))

                pep_count_msms = 0
                hf_best = 0
                hf3_best = 0
                s_id_best = '-1'
                rt_shift_current = np.nan
                fragments_ppm_best = np.nan
                match_best = dict()
                i_matched_best = []
                iar_best = np.nan
                reshaped = False
                start = msms_rt_sorted.searchsorted(rt - shift)
                end = msms_rt_sorted.searchsorted(rt + shift, side='right')
                for RT, iso_down_int_val, iso_up_int_val, iso_down_val, iso_up_val in zip(msms_rt_sorted[start:end], iso_down_int[start:end], iso_up_int[start:end], iso_down[start:end], iso_up[start:end]):
                    iso_range, s = all_msms_int[RT]
                    if mz_int in iso_range:
                        if 1:
                    # iso_range = list(range(mz_int - iso_down_int_val - 2, mz_int + iso_up_int_val + 2, 1))
                    # for mz_int_val in iso_range:
                        # for s in all_msms_int[RT].get(mz_int_val, []):

                            nm_ms2 = s['mz']

                            if nm_ms2 - iso_down_val - 1 <= mz <= nm_ms2 + iso_up_val:

                                pep_count_msms += 1

                                stored = 0
                                # s_id = s['index']
                                s_id = s['id']
                                if (seqm, s_id) in hyper_res:

                                    hf_base, score, score3 = hyper_res[(seqm, s_id)]
                                    if score is not False:
                                        stored = 2
                                    else:
                                        stored = 1

                                if stored == 0:

                                    if seqm not in theor_dict:
                                        theor, theoretical_set = ms2utils.theor_spectrum(seqm, maxcharge=1, aa_mass=kwargs['aa_mass'], reshape=False,
                                                                                        acc_frag=options_for_ms2['acc_frag'], nterm_mass = options_for_ms2['nterm_mass'],
                                                                                        cterm_mass = options_for_ms2['cterm_mass'], nm=m_theor)
                                        theor_dict[seqm] = (theor, theoretical_set, reshaped)
                                    else:
                                        theor, theoretical_set, reshaped = theor_dict[seqm]

                                    hf_base = score_fast_basic(s['fastset'], s['idict'], theoretical_set, options_for_ms2['min_matched'])
                                    hyper_res[(seqm, s_id)] = [hf_base, False, False]

                                if hf_base[0]:
                                    if hf_base[1] >= hf_best:

                                        if stored != 2:

                                            if not reshaped:
                                                theor = ms2utils.reshape_theor_spectrum(theor)
                                                reshaped = True
                                                theor_dict[seqm] = (theor, theoretical_set, reshaped)

                                            score = RNHS3(s, theor, options_for_ms2['acc_frag'], options_for_ms2['acc_frag_ppm'])
                                            score3 = RNHS3(s, theor, options_for_ms2['acc_frag'], options_for_ms2['acc_frag_ppm'])
                                            hyper_res[(seqm, s_id)] = [hf_base, score, score3]

                                        if score['score'] > hf_best:
                                            hf_best = score['score']
                                            hf3_best = score3['score']
                                            s_id_best = s_id
                                            match_best = score['match']
                                            rt_shift_current = rt - RT
                                            i_matched_best = score3['i_matched']
                                            if calibrate_fragments:

                                                tres = get_fragment_mass_tol(s, theor, acc=options_for_ms2['acc_frag'])
                                                fragments_ppm_best = np.median(tres['fmt']) * 2
                                                iar_best = tres['iar']


                                            # spec_best = (s, theor)
                index_out_local.append(df_index)
                s_id_out_local.append(s_id_best)
                hyperscore_out_local.append(hf_best)
                hyperscore3_out_local.append(hf3_best)
                rt_shift_out_local.append(rt_shift_current)
                pep_count_msms_out_local.append(pep_count_msms)
                match_out_local.append(match_best)
                i_matched_out_local.append(i_matched_best)
                if calibrate_fragments:
                    fragments_ppm_out_local.append(fragments_ppm_best)
                    iar_out_local.append(iar_best)
            if not win_sys:
                qout.put((index_out_local, hyperscore_out_local, hyperscore3_out_local, rt_shift_out_local, pep_count_msms_out_local, match_out_local, i_matched_out_local, fragments_ppm_out_local, iar_out_local, s_id_out_local))
            else:
                qout.append((index_out_local, hyperscore_out_local, hyperscore3_out_local, rt_shift_out_local, pep_count_msms_out_local, match_out_local, i_matched_out_local, fragments_ppm_out_local, iar_out_local, s_id_out_local))

            if not win_sys:
                qout.put(None)
            else:
                return qout

        shift = args['rt_shift']
        if shift == 0:
            shift = RT_sigma
            logger.info('setting initial RT shift for MS/MS spectra: %f min' % (shift, ))

        iso_up = []
        iso_down = []

        if args['insource'] == 1:


            all_msms_int = defaultdict(dict)
            for z in MS1OnlyMzML(source=args['ms2mzml']):
                if z['ms level'] == 1:

                    if args['systematic_mass_shift']:
                        z['m/z array'] = z['m/z array'] * (1 - 1e-6 * args['systematic_mass_shift'])

                    z['precursorList'] = {'precursor': [{'selectedIonList': {'selectedIon': [{'selected ion m/z': 600, 'charge state': 2}, ]}}, ]}

                    spectrum = ms2utils.preprocess_spectrum(z, options_for_ms2)
                    if spectrum is not None:
                        RT = float(z['scanList']['scan'][0]['scan start time'])
                        spectrum['mz'] = 600
                        mz_int = int(spectrum['mz'])
                        # all_msms_int[RT].setdefault(mz_int, []).append(spectrum)
                        iso_up.append(9999)
                        iso_down.append(9999)
                        iso_range = set(list(range(mz_int - ceil(iso_down[-1]) - 2, mz_int + ceil(iso_up[-1]) + 2, 1)))
                        all_msms_int[RT] = (iso_range, spectrum)

        else:

            if not args['isowidth']:
                iso_flag = False
            else:
                iso_flag = True
                # iso_up = False
                # iso_down = False
            # else:
            #     iso_up = args['isowidth']
            #     iso_down = args['isowidth']

            all_msms_int = defaultdict(dict)
            mzml_flag = True
            if args['ms2mzml'].lower().endswith('.mzml'):
                a = mzml.read(args['ms2mzml'], use_index=False)
            else:
                a = mgf.read(args['ms2mzml'], read_charges=False, use_index=False)
                mzml_flag = False
            for z in a:
                if not mzml_flag or z['ms level'] == 2:

                    if args['systematic_mass_shift']:
                        z['m/z array'] = z['m/z array'] * (1 - 1e-6 * args['systematic_mass_shift'])

                        if mzml_flag:
                            z['precursorList']['precursor'][0]['selectedIonList']['selectedIon'][0]['selected ion m/z'] = z['precursorList']['precursor'][0]['selectedIonList']['selectedIon'][0]['selected ion m/z'] * (1 - 1e-6 * args['systematic_mass_shift'])
                            z['precursorList']['precursor'][0]['isolationWindow']['isolation window target m/z'] = z['precursorList']['precursor'][0]['isolationWindow']['isolation window target m/z'] * (1 - 1e-6 * args['systematic_mass_shift'])
                        else:
                            z['params']['pepmass'][0] = z['params']['pepmass'][0] * (1 - 1e-6 * args['systematic_mass_shift'])



                    spectrum = ms2utils.preprocess_spectrum(z, options_for_ms2)
                    if spectrum is not None:
                        if mzml_flag:
                            RT = float(z['scanList']['scan'][0]['scan start time'])
                            spectrum['mz'] = spectrum['precursorList']['precursor'][0]['isolationWindow']['isolation window target m/z']
                            mz_int = int(spectrum['mz'])
                            if iso_flag is False:
                                # iso_up = float(spectrum['precursorList']['precursor'][0]['isolationWindow']['isolation window upper offset'])
                                # iso_down = float(spectrum['precursorList']['precursor'][0]['isolationWindow']['isolation window lower offset'])
                                iso_up.append(float(spectrum['precursorList']['precursor'][0]['isolationWindow']['isolation window upper offset']))
                                iso_down.append(float(spectrum['precursorList']['precursor'][0]['isolationWindow']['isolation window lower offset']))
                            else:
                                iso_up.append(args['isowidth'])
                                iso_down.append(args['isowidth'])
                        else:
                            RT = float(z['params']['rtinseconds']) / 60
                            spectrum['mz'] = spectrum['params']['pepmass'][0]
                            mz_int = int(spectrum['mz'])


                
                        # all_msms_int[RT].append(spectrum)
                        # all_msms_int[RT].setdefault(mz_int, []).append(spectrum)
                        iso_range = set(list(range(mz_int - ceil(iso_down[-1]) - 2, mz_int + ceil(iso_up[-1]) + 2, 1)))
                        all_msms_int[RT] = (iso_range, spectrum)
        iso_up_int = np.array([ceil(iso_up_val) for iso_up_val in iso_up])
        iso_down_int = np.array([ceil(iso_up_val) for iso_up_val in iso_down])
        iso_up = np.array(iso_up)
        iso_down = np.array(iso_down)
        logger.debug(iso_up[:5])
        logger.debug(iso_down[:5])

        msms_rt_sorted = np.array(list(all_msms_int.keys()))
        if len(msms_rt_sorted) != len(iso_up):
            logger.warning('Different MS/MS spectra has exactly the same Retention times!')

        idx_for_sort = np.argsort(msms_rt_sorted)
        msms_rt_sorted = msms_rt_sorted[idx_for_sort]
        iso_up = iso_up[idx_for_sort]
        iso_up_int = iso_up_int[idx_for_sort]
        iso_down = iso_down[idx_for_sort]
        iso_down_int = iso_down_int[idx_for_sort]


        n = 1#args['nproc']
        # if n == 0:
        #     try:
        #         n = cpu_count()
        #     except NotImplementedError:
        #         n = 1


        seqs_for_fragment_calibration = true_seqs_full_for_calibration
        df1_for_frag_calib = df1[df1['seqs'].apply(lambda x: x in seqs_for_fragment_calibration)].copy()
        df1_for_frag_calib = df1_for_frag_calib.sort_values(by='Is',ascending=False).drop_duplicates(subset='seqs')
        logger.debug(len(df1_for_frag_calib))

        hyperscore_out, hyperscore3_out, rt_shift_out, pep_count_msms_out, match_out, i_matched_out, fragments_ppm_out_randomly_sorted, iar_out, _ = get_msms_output_results(df1_for_frag_calib, msms_rt_sorted, all_msms_int, iso_down_int, iso_up_int, iso_down, iso_up, shift, calibrate_fragments=True, n=n)


        fragmassdif = []
        for tres in fragments_ppm_out_randomly_sorted:
            # if tres is not False:
            if not np.isnan(tres):
                fragmassdif.append(tres)

        if len(fragmassdif):

            fragmassdif = np.array(fragmassdif)
            optimal_frag_accuracy = np.median(fragmassdif) * 2
            logger.info('optimal fragment accuracy: %.2f ppm' % (optimal_frag_accuracy, ))
            options_for_ms2['acc_frag_ppm'] = optimal_frag_accuracy


        if args['rt_shift'] == 0:

            hyperscore_out, hyperscore3_out, rt_shift_out, pep_count_msms_out, match_out, i_matched_out, _, _, _ = get_msms_output_results(df1_for_frag_calib, msms_rt_sorted, all_msms_int, iso_down_int, iso_up_int, iso_down, iso_up, shift, calibrate_fragments=False, n=n)


            rt_shift_list = []
            for rt_shift_val in rt_shift_out:
                # if rt_shift_val is not False:
                if not np.isnan(rt_shift_val):
                    rt_shift_list.append(rt_shift_val)

            opt_bin_val = opt_bin(rt_shift_list)
            MS1MS2RT_shift, MS1MS2RT_sigma, MS1MS2RT_covvalue = calibrate_RT_gaus(opt_bin_val, -min(rt_shift_list), max(rt_shift_list), rt_shift_list)

            # MS1MS2RT_shift, MS1MS2RT_sigma, MS1MS2RT_covvalue = calibrate_RT_gaus_full(rt_shift_list, bin_if_inf=0.01)
            # logger.debug(MS1MS2RT_shift, MS1MS2RT_sigma)
            shift_l = max(MS1MS2RT_shift - 3 * MS1MS2RT_sigma, -shift)
            shift_r = min(MS1MS2RT_shift + 3 * MS1MS2RT_sigma, shift)
            logger.info('NEW RT shift left = %s', shift_l)
            logger.info('NEW RT shift right = %s', shift_r)
            shift = max(-shift_l, shift_r)




        hyperscore_out, hyperscore3_out, rt_shift_out, pep_count_msms_out, match_out, i_matched_out, _, _, s_id_out = get_msms_output_results(df1, msms_rt_sorted, all_msms_int, iso_down_int, iso_up_int, iso_down, iso_up, shift, calibrate_fragments=False, n=n)




        df1['hyperscore'] = hyperscore_out
        df1['hyperscore3'] = hyperscore3_out
        df1['rt_shift_out'] = rt_shift_out
        df1['pep_count_msms_out'] = pep_count_msms_out
        df1['i_matched_out'] = i_matched_out
        df1['best_spectrum_id'] = s_id_out


        df1['b_count'] = [(sum(z.get(('b', 1), {})) if z is not None else 0) for z in match_out]
        df1['y_count'] = [(sum(z.get(('y', 1), {})) if z is not None else 0) for z in match_out]

        if args['ms2pip']:

            import ms2pip
            dfx = df1[(df1['hyperscore'] > 0)].copy()
            dfx = dfx.drop_duplicates(subset=['seqs', 'ch'])
            dfx['spec_id'] = range(1, len(dfx)+1)
            dfx['spec_id'] = dfx['spec_id'].astype(str)
            dfx['modifications'] = [utils.mods_for_deepLC(seq, aa_to_psi) for seq in dfx['seqs'].values]
            dfx['charge'] = dfx['ch']
            dfx['peptide'] = dfx['seqs']
            dfx[['spec_id', 'modifications', 'peptide', 'charge']].to_csv(base_out_name + '_ms2pip.peprec', index=False, sep='\t')
            out_fragments = ms2pip.predict_batch(base_out_name + '_ms2pip.peprec')
            pred_i_dict = {}
            for pepseq, pepch, pr in zip(dfx['seqs'].values, dfx['ch'].values, out_fragments):
                i_predicted = np.append(pr.predicted_intensity['b'], pr.predicted_intensity['y'])
                pred_i_dict[(pepseq, pepch)] = i_predicted

            def get_correlation_with_preds(x, pred_i_dict):
                i_matched = x['i_matched_out']
                if len(i_matched):
                    if (x['seqs'], x['ch']) in pred_i_dict:
                        i_predicted = pred_i_dict[(x['seqs'], x['ch'])]
                        return np.corrcoef(i_matched, i_predicted)[0][1]
                    else:
                        return 0
                else:
                     return 0

            df1['MS2PIP_corr'] = df1.apply(get_correlation_with_preds, pred_i_dict=pred_i_dict, axis=1)


        kdict = dict()
        ndict = dict()
        kdict[('b', 1)] = dict()
        kdict[('y', 1)] = dict()
        ndict[('b', 1)] = dict()
        ndict[('y', 1)] = dict()
        for plen, match_best, dec_lbl in zip(df1['plen'].values, match_out, df1['decoy'].values):
            if dec_lbl:
                if plen not in kdict[('b', 1)]:
                    kdict[('b', 1)][plen] = match_best.get(('b', 1), np.array([0] * (plen-1))).astype(int)
                    ndict[('b', 1)][plen] = np.array([1] * (plen-1))
                    kdict[('y', 1)][plen] = match_best.get(('y', 1), np.array([0] * (plen-1))).astype(int)
                    ndict[('y', 1)][plen] = np.array([1] * (plen-1))
                else:
                    kdict[('b', 1)][plen] += match_best.get(('b', 1), np.array([0] * (plen-1))).astype(int)
                    ndict[('b', 1)][plen] += 1
                    kdict[('y', 1)][plen] += match_best.get(('y', 1), np.array([0] * (plen-1))).astype(int)
                    ndict[('y', 1)][plen] += 1

        pdict = dict()
        pdict[('b', 1)] = dict()
        pdict[('y', 1)] = dict()
        for plen in range(args['lmin'], args['lmax']+1, 1):
            if plen not in kdict[('b', 1)]:
                pdict[('b', 1)][plen] = np.array([0.0001] * (plen-1))
                pdict[('y', 1)][plen] = np.array([0.0001] * (plen-1))
            else:
                pdict[('b', 1)][plen] = (kdict[('b', 1)][plen] / ndict[('b', 1)][plen]).clip(min=0.0001)
                pdict[('y', 1)][plen] = (kdict[('y', 1)][plen] / ndict[('y', 1)][plen]).clip(min=0.0001)

        v_arr = []
        n_arr = []
        p_arr = []

        for plen, match_best in zip(df1['plen'].values, match_out):

            b_tmp = match_best.get(('b', 1), np.array([False] * (plen-1)))
            y_tmp = match_best.get(('y', 1), np.array([False] * (plen-1)))
            p_arr.append((np.mean(pdict[('b', 1)][plen][b_tmp]) + np.mean(pdict[('y', 1)][plen][y_tmp])) / 2)
            v_arr.append(sum(b_tmp) + sum(y_tmp))
            n_arr.append(2*(plen-1))

        p_arr = np.array(p_arr)
        v_arr = np.array(v_arr)
        n_arr = np.array(n_arr)

        df1['sf'] = utils.calc_sf_all(v_arr, n_arr, p_arr, p_array=True)


        logger.info('Fragment spectra processing was finished')

    #limited CSD information
    if args['csd'] == 1:
        logging.info('Using limited CSD')
        df1['seq_count'] = df1.groupby('peptide')['mass_diff'].transform('count')
        df1['charge_count'] = df1.groupby('peptide')['ch'].transform('nunique')
        df1['im_count'] = df1.groupby('peptide')['im'].transform('nunique')

    #complete CSD information
    elif args['csd'] == 2:
        logging.info('Using complete CSD')
        #imports and functions: should be global?
        import json
        from keras import models

        os.environ["CUDA_VISIBLE_DEVICES"] = ""

        #constants
        PROTON = 1.00727646677
        TINY = 1e-6

        psi_to_single_ptm = {'[Acetyl]-': 'B',
                             '[Carbamidomethyl]': '',
                             'M[Oxidation]': 'J',
                             'S[Phosphorylation]': 'X',
                             'T[Phosphorylation]': 'O',
                             'Y[Phosphorylation]': 'U'}
        #functions
        def reshapeOneHot(X):
            X = np.dstack(X)
            X = np.swapaxes(X, 1, 2)
            X = np.swapaxes(X, 0, 1)
            return X

        def get_single_ptm_code(psi_sequence):
            sequence = psi_sequence
            for ptm in psi_to_single_ptm:
                sequence = sequence.replace(ptm, psi_to_single_ptm[ptm])
            return sequence

        def one_hot_encode_peptide(psi_sequence, MAX_LENGTH = 40):
            peptide = get_single_ptm_code(psi_sequence)
            if len(peptide) > MAX_LENGTH:
                print('Peptide length is larger than maximal length of ', str(MAX_LENGTH))
                return ['', None]
            else:
                AA_vocabulary = 'KRPTNAQVSGILCMJHFYWEDBXOU'#B: acetyl; J: oxidized Met; O: PhosphoT; X: PhosphoS; U: PhosphoY

                one_hot_peptide = np.zeros((len(peptide), len(AA_vocabulary)))

                for j in range(0, len(peptide)):
                    try:
                        aa = peptide[j]
                        one_hot_peptide[j, AA_vocabulary.index(aa)] = 1
                    except:
                        print(f'WARN: "{aa}" is not in vocabulary; it will be skipped')

                no_front_paddings = int((MAX_LENGTH - len(peptide))/2)
                peptide_front_paddings = np.zeros((no_front_paddings, one_hot_peptide.shape[1]))

                no_back_paddings = MAX_LENGTH - len(peptide) - no_front_paddings
                peptide_back_paddings = np.zeros((no_back_paddings, one_hot_peptide.shape[1]))

                full_one_hot_peptide = np.vstack((peptide_front_paddings, one_hot_peptide, peptide_back_paddings))

                return peptide, full_one_hot_peptide

        def expand_charges(row, min_charge, max_charge, mode=1):
            charge = np.arange(min_charge, max_charge + 1).reshape(-1, 1)
            mz = row['massCalib']/charge + PROTON * mode
            index = [f'{int(row["id"])}_{z[0]}' for z in charge]
            result = pd.DataFrame(mz, columns=['mz'], index=index)
            result['z'] = charge
            result['rt_start'] = row['rtStart']
            result['rt_end'] = row['rtEnd']
            if 'FAIMS' in row.keys():
                result['scan_filter'] = f'ms cv={row["FAIMS"]}'

            return result

        def AUC(x, y):
            return (0.5 * (y[1:] + y[:-1]) * (x[1:] - x[:-1])).sum()

        def aggregate_csd(g):
            result = {k: v for k,v in zip(g['z'], g['area'])}
            result['pepid'] = g['pepid'].iloc[0]
            return result

        #imports and functions: end

        logger.info('Running charge-state distribution prediction')

        ## extracting feature CSDs

        faims_mode = np.any(df_features['FAIMS'] != 0)
        logger.debug(f'FAIMS mode: {faims_mode}')

        #find all features that has been maped to sequence
        if faims_mode:
            used_features = df_features.loc[df1['ids'].unique(), ['massCalib', 'rtStart', 'rtEnd', 'FAIMS']].copy()
        else:
            used_features = df_features.loc[df1['ids'].unique(), ['massCalib', 'rtStart', 'rtEnd']].copy()
        used_features['id'] = used_features.index.astype(int)

        logger.debug(f'{used_features.shape[0]} features has been mapped to peptide sequence')

        #expand each feature to 1 - 4 charge states
        mz_table = pd.concat(used_features.apply(expand_charges, args=(1, 4), axis=1).tolist())
        #need better way to filter impossible m/z-s
        mzmin = np.floor(mzraw.min())
        mzmax = np.ceil(mzraw.max())
        mz_table = mz_table.query('mz >= @mzmin & mz <= @mzmax').copy()

        logger.debug(f'{mz_table.shape[0]} XICs scheduled for extraction')

        #writing JSON input for TRFP
        mz_table['tolerance'] = 5
        mz_table['tolerance_unit'] = 'ppm'
        mz_table['comment'] = mz_table.index
        trfp_xic_in = os.path.join(tempfile.gettempdir(), os.urandom(24).hex())
        with open(trfp_xic_in, 'w') as out:
            json.dump(mz_table.drop(['z'], axis=1).apply(lambda row: {k:v for k,v in zip(row.index, row)}, axis=1).tolist(), out)

        #running TRFP to extract XICs (needs RAW file)
        trfp_xic_out = os.path.join(tempfile.gettempdir(), os.urandom(24).hex())

        trfp_params = [args['trfp'], 'xic', '-i', f'{base_out_name[:-9]}.raw', '-b', trfp_xic_out, '-j', trfp_xic_in]

        if os.name != 'nt' and os.path.splitext(args['trfp'])[1].lower() == '.exe':
            trfp_params.insert(0, 'mono')

        logger.info('Running XIC extraction')

        try:
            subprocess.check_output(trfp_params)
            os.remove(trfp_xic_in)
        except subprocess.CalledProcessError as ex:
            logger.error(f'TRFP execution failed\nOutput:\n{ex.output}')
            raise Exception('TRFP XIC extraction failed')

        #read TRFP output
        with open(trfp_xic_out, 'r') as xic_input:
            chromatograms = json.load(xic_input)

        os.remove(trfp_xic_out)

        #calculate AUCs
        mz_table['area'] = [AUC(np.array(cr['RetentionTimes']), np.array(cr['Intensities'])) for cr in chromatograms['Content']]
        mz_table['pepid'] = mz_table['comment'].str.split('_', expand=True).iloc[:, 0].astype(int)

        #building CSD table
        csd_table = pd.DataFrame(mz_table.groupby('pepid').apply(aggregate_csd).tolist())
        csd_table.rename(columns={k:v for k,v in zip(csd_table.columns, csd_table.columns.astype(str))}, inplace=True)
        csd_table = csd_table.reindex(columns=sorted(csd_table.columns))

        #add CSD information
        used_features = used_features.join(csd_table.set_index('pepid', verify_integrity=True), how='left')

        #map CSD of features for the PFM information
        pfm_csd = used_features.reindex(df1['ids'])[['1', '2', '3', '4']].values

        ## predict CSDs for all sequences using the model

        #loading model
        CSD_model = models.load_model(
            os.path.normpath(os.path.join(os.path.dirname(__file__), 'models', 'CSD_model_LCMSMS.hdf5')),
            compile=False)
        CSD_model.compile()

        #using only unique sequences for prediction
        unique_sequences = pd.DataFrame(df1.drop_duplicates('seqs')['seqs'])
        CSD_X = reshapeOneHot(unique_sequences['seqs'].apply(lambda s: one_hot_encode_peptide(s)[1]).values)

        logger.debug(f'{unique_sequences.shape[0]} unique peptide sequence detected')
        logger.info('Running charge-state distribution prediction model')

        #prediction
        CSD_pred = CSD_model.predict(CSD_X, batch_size=2048)
        unique_sequences[['1', '2', '3', '4']] = CSD_pred[:, :4]
        pfm_csd_pred = unique_sequences.set_index('seqs').reindex(df1['seqs']).values

        #masking impossible m/z-s in prediction
        mask = np.isnan(pfm_csd)
        pfm_csd[mask] = 0
        pfm_csd_pred[mask] = 0

        #normalizing CSDs
        pfm_csd = pfm_csd / (pfm_csd.sum(axis=1) + TINY).reshape(-1, 1)
        pfm_csd_pred = pfm_csd_pred / (pfm_csd_pred.sum(axis=1) + TINY).reshape(-1, 1)

        #spectrum angle feature
        df1['z_angle'] = 1 - 2 * np.arccos((pfm_csd * pfm_csd_pred).sum(axis=1) /\
            (np.linalg.norm(pfm_csd, 2, axis=1) * np.linalg.norm(pfm_csd_pred, 2, axis=1) + TINY)) / np.pi

        #adding average_charge
        pfm_csd = np.concatenate([pfm_csd, (pfm_csd * np.arange(1, 5).reshape(1, 4)).sum(axis=1).reshape(-1, 1)], axis=1)
        pfm_csd_pred = np.concatenate([pfm_csd_pred, (pfm_csd_pred * np.arange(1, 5).reshape(1, 4)).sum(axis=1).reshape(-1, 1)], axis=1)

        #prediction error features for individual intensities and average charge
        z_deltas = pfm_csd - pfm_csd_pred
        df1[[f'z{z}_err' for z in '1234a']] = (z_deltas - z_deltas.mean(axis=0)) / z_deltas.std(axis=0).reshape(1, -1)

        logger.info('Charge-state distribution features added')

    p1 = set(resdict['seqs'])

    prots_spc2 = defaultdict(set)
    for pep, proteins in pept_prot.items():
        if pep in p1:
            for protein in proteins:
                prots_spc2[protein].add(pep)

    for k in protsN:
        if k not in prots_spc2:
            prots_spc2[k] = set([])
    prots_spc = dict((k, len(v)) for k, v in prots_spc2.items())

    names_arr = np.array(list(prots_spc.keys()))
    v_arr = np.array(list(prots_spc.values()))
    n_arr = np.array([protsN[k] for k in prots_spc])

    top100decoy_score = [prots_spc.get(dprot, 0) for dprot in protsN if isdecoy_key(dprot)]
    top100decoy_N = [val for key, val in protsN.items() if isdecoy_key(key)]
    p = np.mean(top100decoy_score) / np.mean(top100decoy_N)
    logger.info('Stage 3 search: probability of random match for theoretical peptide = %.3f', p)

    prots_spc = dict()
    all_pvals = utils.calc_sf_all(v_arr, n_arr, p)
    for idx, k in enumerate(names_arr):
        prots_spc[k] = all_pvals[idx]

    target_prots_25_fdr = set([x[0] for x in aux.filter(prots_spc.items(), fdr=0.25, key=escore, is_decoy=isdecoy, remove_decoy=False, formula=1, full_output=True, correction=0)])
    df1['proteins'] = df1['seqs'].apply(lambda x: ';'.join(pept_prot[x]))
    df1['decoy2'] = df1['decoy']
    df1['decoy'] = df1['proteins'].apply(lambda x: all(z not in target_prots_25_fdr for z in x.split(';')))
    df1['top_25_targets'] = df1['decoy']


    if len(target_prots_25_fdr) <= 25:
        logger.info('Low number of identified proteins, turning off LightGBM...')
        filtered_prots = sorted(prots_spc.items(), key=lambda x: -x[1])[:25]
        skip_ml = 1
    else:
        skip_ml = 0

    if args['ml'] and not skip_ml:

        logger.info('Start Machine Learning on PFMs...')

        MAX_EVALS = 25

        out_file = os.path.join(tempfile.gettempdir(), os.urandom(24).hex())
        of_connection = open(out_file, 'w')
        writer = csv.writer(of_connection)

        headers = ['auc', 'params', 'iteration', 'all_res']
        writer.writerow(headers)
        of_connection.close()

        all_id_list = list(set(df1[df1['decoy']]['peptide']))
        np.random.RandomState(seed=SEED).shuffle(all_id_list)
        seq_gmap = {}
        for idx, split in enumerate(np.array_split(all_id_list, 3)):
            for id_ftr in split:
                seq_gmap[id_ftr] = idx

        all_id_list = list(set(df1[~df1['decoy']]['peptide']))
        np.random.RandomState(seed=SEED).shuffle(all_id_list)
        for idx, split in enumerate(np.array_split(all_id_list, 3)):
            for id_ftr in split:
                seq_gmap[id_ftr] = idx



        # df1['G'] = df1['peptide'].apply(lambda x: seq_gmap[x])
        df1['G'] = df1['peptide'].map(seq_gmap)

        # train = df1[~df1['decoy']]
        # train_extra = df1[df1['decoy']]
        # train_extra = train_extra.sample(frac=min(1.0, len(train)/len(train_extra)))
        # train = pd.concat([train, train_extra], ignore_index=True).reset_index(drop=True)
        # random_results = random_search_pfms(train, param_grid, out_file, MAX_EVALS)

        random_results = random_search_pfms(df1, param_grid, out_file, MAX_EVALS)

        random_results = pd.read_csv(out_file)
        random_results = random_results[random_results['auc'] != 'auc']
        random_results['params'] = random_results['params'].apply(lambda x: ast.literal_eval(x))
        convert_dict = {'auc': float,
                    }
        random_results = random_results.astype(convert_dict)


        bestparams = random_results.sort_values(by='auc',ascending=False)['params'].values[0]

        bestparams['num_threads'] = args['nproc']



        for group_val in range(3):

            mask = df1['G'] == group_val
            test_df = df1[mask]
            test_ids = set(test_df['ids'])
            train_df = df1[(~mask) & (df1['ids'].apply(lambda x: x not in test_ids))]

            # mask2 = train['G'] != group_val

            # train_df = train[(mask2) & (train['ids'].apply(lambda x: x not in test_ids))]


            feature_columns = get_features_pfms(train_df)
            model = get_cat_model_final_pfms(train_df[~train_df['decoy2']], bestparams, feature_columns)

            preds_tmp = model.predict(get_X_array(test_df, feature_columns))
            df1.loc[mask, 'preds'] = rankdata(preds_tmp, method='ordinal') / sum(mask)

        df1 = df1.copy().reset_index(drop=True)
        df1['preds'] = pd.to_numeric(df1['preds'], errors='coerce')
        df1['preds'] = df1['preds'].astype(float)
        df1['qpreds'] = pd.qcut(df1['preds'], 50, labels=range(50))

        df1['decoy'] = df1['decoy2']

        sorted_indices = np.argsort(df1['preds'].values)
        df1u = df1.iloc[sorted_indices].copy()
        # df1u = df1.sort_values(by='preds')

        df1u = df1u.drop_duplicates(subset='seqs')

        qval_ok = 0
        for qval_cur in range(50):
            df1ut = df1u[df1u['qpreds'] == qval_cur]
            decoy_ratio = df1ut['decoy'].sum() / len(df1ut)
            if decoy_ratio < ml_correction:
                qval_ok = qval_cur
            else:
                break
        logger.info('%d %% of PFMs were removed from protein scoring after Machine Learning', (100 - (qval_ok+1)*2))

    #CHECK merge conflict was from here
        df1u = df1u[df1u['qpreds'] <= qval_ok]#.copy()

        df1u['qpreds'] = pd.qcut(df1u['preds'], 10, labels=range(10))

        qdict = dict()
        for v in df1u.groupby('qpreds', observed=False):
            qdict[v[0]] = v[1]['preds'].max()
        df1['qpreds'] = 11
        for qv, pv in sorted(qdict.items(), key=lambda x: -x[0]):
            df1.loc[df1['preds'] <= pv, 'qpreds'] = qv

# #to here

    else:
        df1['decoy'] = df1['decoy2']
        df1['preds'] = np.power(df1['mass_diff'], 2) + np.power(df1['rt_diff'], 2)
        try:
            df1['qpreds'] = pd.qcut(df1['preds'], 10, labels=range(10)).astype(int)
        except:
            df1['qpreds'] = 0


    df1.to_csv(base_out_name + '_PFMs_ML.tsv', sep='\t', index=False)

    if args['write_pin']:
        outfile = base_out_name + '_PFMs_ML.pin'
        df1_pin = df1.copy()

        df1_pin['Label'] = df1_pin['decoy'].apply(getlabel)
        df1_pin['index'] = df1_pin.index
        df1_pin['SpecId'] = df1_pin['index'] + 1
        df1_pin['ScanNr'] = df1_pin['index'] + 1
        
        df1_pin['Peptide'] = df1_pin['seqs'].apply(lambda x: 'K.' + x + '.K')
        df1_pin['Proteins'] = df1_pin['proteins']

        df00 = df1_pin[get_features_for_pin(df1_pin)]
        df00_col = list(df00.columns.values)
        df00_col.remove('SpecId')
        df00_col.remove('Label')
        df00_col.remove('ScanNr')
        df00_col.remove('Peptide')
        df00_col.remove('Proteins')
        
        df00_col.insert(0, 'ScanNr')
        df00_col.insert(0, 'Label')
        df00_col.insert(0, 'SpecId')
        df00_col.append('Peptide')
        df00_col.append('Proteins')
        
        dft = df00.reindex(columns=df00_col)
        dft.to_csv(path_or_buf=outfile, index=False, sep='\t')
        with open(outfile, 'r') as f :
            lines = list(f.readlines())
        outf = open(outfile, 'w')
        for l in lines:
            tmp = l.split('\t')
            outf.write('\t'.join(tmp[:-1]) + '\t' + '\t'.join(tmp[-1].split(';')))
        outf.close()



    if args['write_pepxml']:


        # from identipy import utils as ms2utils
        # settings_like_ms2 = utils.get_settings_like_ms2(args)


        utils.write_pepxml(fname.replace('.features.tsv', '.mzML'), args, df1, pept_prot)

    df1 = df1[df1['qpreds'] <= 10]

    resdict = {}
    resdict['seqs'] = df1['seqs'].to_numpy(dtype=object)
    resdict['qpreds'] = df1['qpreds'].values
    resdict['ids'] = df1['ids'].values

    mass_diff = resdict['qpreds']
    rt_diff = []
    if skip_ml:
        mass_diff = np.zeros(len(mass_diff))

    p1 = set(resdict['seqs'])

    prots_spc2 = defaultdict(set)
    for pep, proteins in pept_prot.items():
        if pep in p1:
            for protein in proteins:
                prots_spc2[protein].add(pep)

    for k in protsN:
        if k not in prots_spc2:
            prots_spc2[k] = set([])
    prots_spc = dict((k, len(v)) for k, v in prots_spc2.items())

    names_arr = np.array(list(prots_spc.keys()))
    v_arr = np.array(list(prots_spc.values()))
    n_arr = np.array([protsN[k] for k in prots_spc])

    top100decoy_score = [prots_spc.get(dprot, 0) for dprot in protsN if isdecoy_key(dprot)]
    top100decoy_N = [val for key, val in protsN.items() if isdecoy_key(key)]
    p = np.mean(top100decoy_score) / np.mean(top100decoy_N)
    logger.info('Final stage search: probability of random match for theoretical peptide = %.3f', p)


    prots_spc = dict()
    all_pvals = utils.calc_sf_all(v_arr, n_arr, p)
    for idx, k in enumerate(names_arr):
        prots_spc[k] = all_pvals[idx]

    sf = args['separate_figures']

    top_proteins = final_iteration(resdict, mass_diff, rt_diff, pept_prot, protsN, base_out_name, prefix, isdecoy, isdecoy_key, escore, fdr, args['nproc'], out_log, fname, separate_figures=sf)




    if args['semi'] == 1:
        print(len(p1))
        protsN_semi, pept_prot3, pept_prot_semi, protsN3 = utils.get_prot_pept_map_semi(args, pept_prot, p1)

        protsN_semi_backpep = dict()
        for origpep, peps in protsN_semi.items():
            for pep in peps:
                if pep != origpep:
                    protsN_semi_backpep[pep] = origpep

        resdict_semi = get_resdict(pept_prot_semi, **kwargs)
        print(len(resdict_semi['seqs']))
        # Add mass correction

        # Add instrument correction
        df1 = pd.DataFrame()
        df1['mass diff'] = resdict_semi['md']
        df1['iorig'] = resdict_semi['iorig']
        df1['mzraw'] = mzraw[df1['iorig'].values]
        df1['mass diff corrected'] = df1['mass diff'] / np.sqrt(df1['mzraw']) * np.sqrt(600)

        resdict_semi['md'] = df1['mass diff corrected'].values

        e_all = abs(resdict_semi['md'] - mass_shift) / (mass_sigma)
        r = 3.0
        e_ind = e_all <= r
        resdict_semi = filter_results(resdict_semi, e_ind)








        pepdict = dict()
        p1 = set(resdict_semi['seqs'])
        seqs_batch = list(p1)

        df_for_check = pd.DataFrame({
            'seq': seqs_batch,
            # 'modifications': [utils.mods_for_deepLC(seq, aa_to_psi) for seq in seqs_batch],
        })

        nsx = [utils.mods_for_deepLC4(seq, trans_table) for seq in seqs_batch]
        # nsx = [utils.mods_for_deepLC4(seq, aa_to_psi) for seq in seqs_batch]

        psm_list_tmp = []
        for idx, pepseq in enumerate(nsx):
            psm_list_tmp.append(psm_utils.PSM(peptidoform=pepseq, spectrum_id=idx+1, retention_time=0))
        psms_list_check = psm_utils.PSMList(psm_list=psm_list_tmp)

        preds_all_check = deeplc.predict(psms_list_check, return_matrix=True)
        calibrate_dict, rt_min_clip, rt_max_clip, model_idx = best_calib
        preds2_check = preds_all_check[:, model_idx]
        preds3 = utils.calibration_core2(preds2_check, calibrate_dict)
        preds3 = preds3.clip(rt_min_clip, rt_max_clip)
        df_for_check['pr'] =  preds3


        if args['rd_correction'] == 1:
            df_for_check['plen'] = df_for_check['seq'].apply(lambda x: len(x))
            df_for_check['pr'] = df_for_check.apply(lambda x: x['pr'] - rt_cor_dict[x['plen']], axis=1)
        pepdict_batch = df_for_check.set_index('seq')['pr'].to_dict()
        pepdict.update(pepdict_batch)
        # pepdict.update(zip(df_for_check['seq'].to_numpy(), df_for_check['pr'].to_numpy()))

        rt_pred = np.array([pepdict[s] for s in resdict_semi['seqs']])
        # seqs = resdict_semi['seqs']
        # rt_pred = np.fromiter(map(pepdict.__getitem__, seqs), dtype=np.float64, count=len(seqs))
        rt_pred = rt_pred.clip(rt_min_clip, rt_max_clip)



        # rt_diff = np.array([rts[iorig] for iorig in resdict['iorig']]) - rt_pred
        rt_diff = rt_pred - np.array([rts[iorig] for iorig in resdict_semi['iorig']]) - XRT_shift
        # rt_diff = resdict['rt'] - rt_pred
        e_all = (rt_diff) ** 2 / (RT_sigma ** 2)
        r = 9.0
        e_ind = e_all <= r

        resdict_semi = filter_results(resdict_semi, e_ind)



        # Update for DeepLC v4.

        # p1 = set(resdict_semi['seqs'])
        # pepdict = dict()
        # seqs_batch = list(p1)
        # df_for_check = pd.DataFrame({
        #     'seq': seqs_batch,
        #     'modifications': [utils.mods_for_deepLC(seq, aa_to_psi) for seq in seqs_batch],
        # })
        # df_for_check['pr'] =  dlc.make_preds(seq_df=df_for_check)
        # if args['rd_correction'] == 1:
        #     df_for_check['plen'] = df_for_check['seq'].apply(lambda x: len(x))
        #     df_for_check['pr'] = df_for_check.apply(lambda x: x['pr'] - rt_cor_dict[x['plen']], axis=1)
        # pepdict_batch = df_for_check.set_index('seq')['pr'].to_dict()
        # pepdict.update(pepdict_batch)

        # rt_pred = np.array([pepdict[s] for s in resdict_semi['seqs']])
        # rt_diff = rt_pred - np.array([rts[iorig] for iorig in resdict_semi['iorig']]) - XRT_shift
        # e_all = (rt_diff) ** 2 / (RT_sigma ** 2)
        # r = 9.0
        # e_ind = e_all <= r
        # resdict_semi = filter_results(resdict_semi, e_ind)


        with open(base_out_name + '_PFMs_extended.tsv', 'w') as output:
            output.write('sequence\tmass diff\tRT diff\tpeak_id\tIntensity\tIntensitySum\tnScans\tnIsotopes\tproteins\tpeptides\tm/z\tRT\taveragineCorr\tcharge\tion_mobility\n')
            # for seq, md, rtd, iorig in zip(resdict_semi['seqs'], resdict_semi['md'], rt_diff, resdict_semi['iorig']):
            for seq, md, rtd, iorig in zip(resdict_semi['seqs'], resdict_semi['md'], resdict_semi['md'], resdict_semi['iorig']):
                peak_id = ids[iorig]
                I = Is[iorig]
                Isum = Isums[iorig]
                nScans = Scans[iorig]
                nIsotopes = Isotopes[iorig]
                mzr = mzraw[iorig]
                rtr = rts[iorig]
                av = avraw[iorig]
                ch = charges[iorig]
                im = imraw[iorig]
                output.write('\t'.join((seq, str(md), str(rtd), str(peak_id), str(I), str(Isum), str(nScans), str(nIsotopes), ';'.join(pept_prot_semi[seq]), ';'.join(pept_prot3[seq]), str(mzr), str(rtr), str(av), str(ch), str(im))) + '\n')


    logger.info('The search for file %s is finished.', base_out_name)

def worker(qin, qout, mass_diff, rt_diff, resdict, protsN, pept_prot, isdecoy_key, isdecoy, fdr, prots_spc_basic2, win_sys=False):

    for item in (iter(qin.get, None) if not win_sys else qin):
        mass_koef, rtt_koef = item
        e_ind = mass_diff <= mass_koef
        resdict2 = filter_results(resdict, e_ind)

        features_dict = dict()
        for pep in set(resdict2['seqs']):
            for bprot in pept_prot[pep]:
                prot_score = prots_spc_basic2[bprot]
                if prot_score > features_dict.get(pep, [-1, ])[-1]:
                    features_dict[pep] = (bprot, prot_score)

        prots_spc_basic = dict()

        p1 = set(resdict2['seqs'])

        pep_pid = defaultdict(set)
        pid_pep = defaultdict(set)
        banned_dict = dict()
        for pep, pid in zip(resdict2['seqs'], resdict2['ids']):
            pep_pid[pep].add(pid)
            pid_pep[pid].add(pep)
            if pep in banned_dict:
                banned_dict[pep] += 1
            else:
                banned_dict[pep] = 1

        banned_pids_total = set()

        if len(p1):

            n_map_dict = defaultdict(list)
            for k, v in protsN.items():
                n_map_dict[v].append(k)

            decoy_set = {k for k in protsN if isdecoy_key(k)}
            top100decoy_N = sum(protsN[k] for k in decoy_set)
            names_arr = np.array(list(protsN.keys()))
            n_arr = np.array([protsN[k] for k in names_arr])

            prots_spc_final = dict()
            prots_spc_copy = False
            prots_spc2 = False
            unstable_prots = set()
            p0 = False

            prev_best_score = 1e6

            # names_arr = False
            tmp_spc_new = False
            # decoy_set = False

            cnt_target_final = 0
            cnt_decoy_final = 0

            while 1:
                if not prots_spc2:

                    best_match_dict = dict()

                    # decoy_set = set()
                    # for k in protsN:
                    #     if isdecoy_key(k):
                    #         decoy_set.add(k)
                    # decoy_set = list(decoy_set)


                    prots_spc2 = defaultdict(set)
                    # for pep, proteins in pept_prot.items():
                    #     if pep in p1:
                    for pep in p1:
                        proteins = pept_prot[pep]
                        for protein in proteins:
                            if protein == features_dict[pep][0]:
                                prots_spc2[protein].add(pep)
                    unstable_prots = set(prots_spc2.keys())

                    for k in protsN:
                        if k not in prots_spc2:
                            prots_spc2[k] = set([])
                    prots_spc2 = dict(prots_spc2)

                    # top100decoy_N = sum([val for key, val in protsN.items() if isdecoy_key(key)])

                    # names_arr = np.array(list(prots_spc2.keys()))
                    # n_arr = np.array([protsN[k] for k in names_arr])

                    tmp_spc_new = dict((k, len(v)) for k, v in prots_spc2.items())


                    top100decoy_score_tmp = {dprot: tmp_spc_new.get(dprot, 0) for dprot in decoy_set}
                    top100decoy_score_tmp_sum = float(sum(top100decoy_score_tmp.values()))

                    prots_spc_basic = False

                prots_spc = tmp_spc_new
                if not prots_spc_copy:
                    prots_spc_copy = deepcopy(prots_spc)

                for v in decoy_set.intersection(unstable_prots):
                    top100decoy_score_tmp_sum -= top100decoy_score_tmp[v]
                    top100decoy_score_tmp[v] = prots_spc.get(v, 0)
                    top100decoy_score_tmp_sum += top100decoy_score_tmp[v]

                p = top100decoy_score_tmp_sum / top100decoy_N
                if not p0:
                    p0 = float(p)

                n_change = set(protsN[k] for k in unstable_prots)
                if len(best_match_dict) == 0:
                    n_change = sorted(n_change)


                get_spc = prots_spc.get
                for n_val in n_change:
                    cur_best = best_match_dict.get(n_val)
                    if cur_best is None or cur_best in unstable_prots:
                        best_match_dict[n_val] = max(n_map_dict[n_val], key=get_spc)


                n_arr_small = []
                names_arr_small = []
                v_arr_small = []
                max_k = 0

                for k, v in best_match_dict.items():
                    num_matched = prots_spc[v]
                    if num_matched >= max_k:

                        max_k = num_matched

                        n_arr_small.append(k)
                        names_arr_small.append(v)
                        v_arr_small.append(prots_spc[v])

                # prots_spc_basic = dict()
                all_pvals = utils.calc_sf_all(np.array(v_arr_small), n_arr_small, p)

                # for idx, k in enumerate(names_arr_small):
                #     prots_spc_basic[k] = all_pvals[idx]

                # best_prot = utils.keywithmaxval(prots_spc_basic)
                # best_score = min(prots_spc_basic[best_prot], prev_best_score)

                best_idx = int(np.argmax(all_pvals))
                best_prot = names_arr_small[best_idx]
                best_score = float(all_pvals[best_idx])


                prev_best_score = best_score

                unstable_prots = set()
                if best_prot not in prots_spc_final:
                    prots_spc_final[best_prot] = best_score
                    banned_pids = set()
                    for pep in prots_spc2[best_prot]:
                        for pid in pep_pid[pep]:
                            if pid not in banned_pids_total:
                                banned_pids.add(pid)
                    for pid in banned_pids:#banned_pids.difference(banned_pids_total):
                        for pep in pid_pep[pid]:
                            banned_dict[pep] -= 1
                            if banned_dict[pep] == 0:
                                best_prot_val = features_dict[pep][0]
                                tmp_spc_new[best_prot_val] -= 1
                                unstable_prots.add(best_prot_val)
                                # for bprot in pept_prot[pep]:
                                #     if bprot == best_prot_val:
                                #         tmp_spc_new[bprot] -= 1
                                #         unstable_prots.add(bprot)

                    banned_pids_total.update(banned_pids)

                    if best_prot in decoy_set:
                        cnt_decoy_final += 1
                    else:
                        cnt_target_final += 1

                else:
                    prots_spc_basic = dict()
                    v_arr = np.array([prots_spc[k] for k in names_arr])
                    all_pvals = utils.calc_sf_all(v_arr, n_arr, p)
                    for idx, k in enumerate(names_arr):
                        prots_spc_basic[k] = all_pvals[idx]

                    for k, v in prots_spc_basic.items():
                        if k not in prots_spc_final:
                            prots_spc_final[k] = v

                    break

                # prots_spc_basic[best_prot] = 0

                try:
                    prot_fdr = cnt_decoy_final / cnt_target_final
                    # prot_fdr = aux.fdr(prots_spc_final.items(), is_decoy=isdecoy)
                except:
                    prot_fdr = 100.0
                if prot_fdr >= 12.5 * fdr:

                    prots_spc_basic = dict()
                    v_arr = np.array([prots_spc[k] for k in names_arr])
                    all_pvals = utils.calc_sf_all(v_arr, n_arr, p)
                    for idx, k in enumerate(names_arr):
                        prots_spc_basic[k] = all_pvals[idx]

                    for k, v in prots_spc_basic.items():
                        if k not in prots_spc_final:
                            prots_spc_final[k] = v
                    break

        if mass_koef == 9:
            item2 = prots_spc_copy
        else:
            item2 = False
        if not win_sys:
            qout.put((prots_spc_final, item2))
        else:
            qout.append((prots_spc_final, item2))
    if not win_sys:
        qout.put(None)
    else:
        return qout



