"""Copy the dated trees of the repository-scan candidates from the download
cache into trees/<id>/ and report checksum, tip count and root height.

Usage: python3 -I stage_trees.py CACHE_DIR TREES_DIR OUT.json
"""
import hashlib
import io
import json
import os
import re
import sys
import tarfile
import zipfile

import dendropy

# (id, cache file, member inside the archive or None, name in trees/<id>/)
SPEC = [
    ('cand30', 'Supplementary_Archive_7_divgergence_date_analyses.tar.gz',
     'Supplementary_Archive_7_divgergence_date_analyses/Acer_FigTree_Long.tre', 'Acer_FigTree_Long.tre'),
    ('cand30', 'Supplementary_Archive_7_divgergence_date_analyses.tar.gz',
     'Supplementary_Archive_7_divgergence_date_analyses/RootedNucleotideDatingTree.calib.tre', 'RootedNucleotideDatingTree.calib.tre'),
    ('cand30', 'Supplementary_Archive_7_divgergence_date_analyses.tar.gz',
     'Supplementary_Archive_7_divgergence_date_analyses/mcmctree.ctl', 'mcmctree.ctl'),
    ('cand31', 'BI_reduced90.tre', None, 'BI_reduced90.tre'),
    ('cand33', 'FigTree_DivergenceTimes.tre', None, 'FigTree_DivergenceTimes.tre'),
    ('cand33', 'MCMCinput_withFossilCalibrations.newick', None, 'MCMCinput_withFossilCalibrations.newick'),
    ('cand37', 'Ophiojura_79taxa_BEAST_MCCtree.tre', None, 'Ophiojura_79taxa_BEAST_MCCtree.tre'),
    ('cand39', 'Datasets_Santibanez_et_al_2022.zip', 'Datasets_Santibanez_et_al_2022/Trees/mcmc_correlated.tre', 'mcmc_correlated.tre'),
    ('cand42', 'Supplementary_file_1_-_dating_analyses_1.tre', None, 'dating_analyses_1.tre'),
    ('cand42', 'Supplementary_file_2_-_dating_analyses_2.tre', None, 'dating_analyses_2.tre'),
    ('cand42', 'Supplementary_file_3_-_dating_analyses_3.tre', None, 'dating_analyses_3.tre'),
    ('cand42', 'Supplementary_file_4_-_dating_analyses_4.tre', None, 'dating_analyses_4.tre'),
    ('cand43', 'NER_TIME_output.tre', None, 'NER_TIME_output.tre'),
    ('cand43', 'NER_TIME_input.tre', None, 'NER_TIME_input.tre'),
    ('cand45', 'mcmctree_dated_tree.tre', None, 'mcmctree_dated_tree.tre'),
    ('cand45', 'mcmctree_dated_tree_tips_renamed.tre', None, 'mcmctree_dated_tree_tips_renamed.tre'),
    ('cand45', 'mcmctree_calibrated_tree.tre', None, 'mcmctree_calibrated_tree.tre'),
    ('cand45', 'mcmctree_config_step2.ctl', None, 'mcmctree_config_step2.ctl'),
    ('cand46', 'trees.tar.gz', 'trees/mcmctree_nt123_125M.nex', 'mcmctree_nt123_125M.nex'),
    ('cand46', 'trees.tar.gz', 'trees/mcmctree_aa_100M.nex', 'mcmctree_aa_100M.nex'),
    ('cand46', 'mcmctree.tar.gz', 'mcmctree/Nt_partitions_123.newick', 'Nt_partitions_123.newick'),
    ('cand46', 'mcmctree.tar.gz', 'mcmctree/150M_nt123_mcmctree.ctl', '150M_nt123_mcmctree.ctl'),
    ('cand48', 'Supplementary_Material.zip', '3.MCMCTREE/FigTree.skewnormal.01.tre', 'FigTree.skewnormal.01.tre'),
    ('cand48', 'Supplementary_Material.zip', '3.MCMCTREE/FigTree.skewnormal.02.tre', 'FigTree.skewnormal.02.tre'),
    ('cand48', 'Supplementary_Material.zip', '3.MCMCTREE/FigTree.uniform01.tre', 'FigTree.uniform01.tre'),
    ('cand48', 'Supplementary_Material.zip', '3.MCMCTREE/FigTree.uniform02.tre', 'FigTree.uniform02.tre'),
    ('cand48', 'Supplementary_Material.zip', '3.MCMCTREE/matrix50.mfp.skNormal.nwk', 'matrix50.mfp.skNormal.nwk'),
    ('cand48', 'Supplementary_Material.zip', '3.MCMCTREE/matrix50.mfp.uniform.nwk', 'matrix50.mfp.uniform.nwk'),
    ('cand49', 'Cucujiformia_Zenodo_data.zip', 'Cucujiformia_Zenodo_data/MCMC/3-divergence/run1/FigTree.tre', 'FigTree_run1.tre'),
    ('cand49', 'Cucujiformia_Zenodo_data.zip', 'Cucujiformia_Zenodo_data/MCMC/3-divergence/run2/FigTree.tre', 'FigTree_run2.tre'),
    ('cand49', 'Cucujiformia_Zenodo_data.zip', 'Cucujiformia_Zenodo_data/MCMC/mcmc-input-cucujoidea-10.11.txt', 'mcmc-input-cucujoidea-10.11.txt'),
    ('cand49', 'Cucujiformia_Zenodo_data.zip', 'Cucujiformia_Zenodo_data/MCMC/mcmctree.ctl', 'mcmctree.ctl'),
    ('cand49', 'Cucujiformia_Zenodo_data.zip', 'Cucujiformia_Zenodo_data/LTT_MiSSE/input/Cucujiformia_134tips_dated_tree_Ma.nwk', 'Cucujiformia_134tips_dated_tree_Ma.nwk'),
    ('cand52', 'Lutzoni_fungi_timetree.nex', None, 'Lutzoni_fungi_timetree.nex'),
]
for run in ('run1', 'run2', 'run3', 'run4'):
    SPEC.append(('cand40', 'Supplementary_Archive_3.zip', f'Supplementary Archive 3/dated_trees/FigTree_C80_{run}.tre', f'FigTree_C80_{run}.tre'))
SPEC += [('cand40', 'Supplementary_Archive_3.zip', 'Supplementary Archive 3/Orthoptera_calibrations.tre', 'Orthoptera_calibrations.tre'),
         ('cand40', 'Supplementary_Archive_3.zip', 'Supplementary Archive 3/Orthoptera_mcmctree.ctl', 'Orthoptera_mcmctree.ctl')]
for v in ('IGR_noSA', 'IGR_SA', 'TK02_noSA', 'TK02_SA'):
    SPEC.append(('cand38', 'Trees.zip', f'Trees/{v}_MCC.nex', f'{v}_MCC.nex'))
for d in ('AA', 'NT2'):
    for b in ('1', '2'):
        SPEC.append(('cand44', 'Analysis_n_scripts.zip', f'Analysis_n_scripts/7.MCMCtree/{d}_Sub_RF_Mixture/BSS_{b}/FigTree.tre',
                     f'FigTree_{d}_BSS{b}.tre'))
for n in ('Crematogastrini_BEAST2_UCE-50-best-CP_MCC_tree[Figure_S3]tre.tre',
          'Crematogastrini_BEAST2_UCE-50-best-ST_MCCtree[Figure_S4].tre',
          'Crematogastrini_BEAST2_UCE-50-random1_MCC_tree[Figure_S5].tre',
          'Crematogastrini_BEAST2_UCE-50-random2_MCC_tree[Figure_S6]..tre'):
    short = re.sub(r'\[.*', '', n).replace('Crematogastrini_BEAST2_', '') + '.tre'
    SPEC.append(('cand47', 'Treefiles.zip', 'Treefiles/' + n, short))
for n in ('50RELEC_50UCE_BEAST2_50mil_10burn.tre', '50RELEC_50UCE_BEAST2_hydrofix_50mil_10burn.tre',
          '50RELEC_50UCE_BEAST2_hydrofix_BD_treeprior_50mil_10burn.tre',
          '50RELEC_50UCE_BEAST2_hydrofix_diffuse_clockprior_50mil_10burn.tre',
          'Addexons_50percomp_400bp_BEAST2_10burn.tre'):
    SPEC.append(('cand50', 'Supplemental_File_9_Trees.tar.gz', 'Supplemental_File_8_Trees/BEAST2/' + n, n))
for sub, pre in (('75_no_?Haplotaxidae_sp_PB_dating_output/all_sites', '75-noHap-allsites'),
                 ('75_no_?Haplotaxidae_sp_PB_dating_output/gappy_sites_removed', '75-noHap-gapsremoved'),
                 ('75_unfilt_PB_dating_output', '75-unfilt')):
    for c in range(1, 5):
        SPEC.append(('cand35', 'dating.zip', f'dating/{sub}/{pre}-chain{c}.chronogram.tre', f'{pre}-chain{c}.chronogram.tre'))
for k in (8, 12, 16, 53, 88, 165, 170, 188, 216, 222):
    SPEC.append(('cand53', 'Varga_2019_NEE_PhyloBayes_FastDate.zip',
                 f'PhyloBayes_FastDate/PhyloBayes_output/fb_{k}.chain_sample.chronogram', f'fb_{k}.chain_sample.chronogram'))
for n in ('r8s_default_calibration_scheme.tre', 'r8s_kohler_etal_calibration_scheme1.tre',
          'r8s_kohler_etal_calibration_scheme2.tre', 'Genome_MolClock_mcmctree_input_tree.tree'):
    SPEC.append(('cand53', 'Varga_2019_NEE_Genome_MolecularClock.zip', 'Genome_chrono/' + n, n))
SPEC.append(('cand53', 'Species_name_match.csv', None, 'Species_name_match.csv'))


def member(path, name):
    if path.endswith('.zip'):
        with zipfile.ZipFile(path) as z:
            return z.read(name)
    with tarfile.open(path) as t:
        return t.extractfile(name).read()


def stats(data):
    text = data.decode('utf8', 'replace')
    for schema in ('nexus', 'newick'):
        try:
            tr = dendropy.Tree.get(data=text, schema=schema, preserve_underscores=True,
                                   suppress_internal_node_taxa=True, suppress_leaf_node_taxa=False)
            if tr.seed_node is None or len(tr.leaf_nodes()) < 2:
                continue
            tips = len(tr.leaf_nodes())
            if all(e.length is not None for e in tr.postorder_edge_iter() if e.tail_node):
                tr.calc_node_root_distances()
                h = max(n.root_distance for n in tr.leaf_nodes())
                hs = [n.root_distance for n in tr.leaf_nodes()]
                return tips, round(h, 4), round(max(hs) - min(hs), 4)
            return tips, None, None
        except Exception:
            continue
    # fallback: MCMCTree FigTree files ('UTREE 1 = ...') and bare newick with
    # annotations; strip comments and keep the first parenthesised tree
    clean = re.sub(r'\[[^\]]*\]', '', text)
    m = re.search(r'\(.*\)\s*(?::\s*[0-9.eE+-]+)?\s*;', clean, re.S)
    if m:
        try:
            tr = dendropy.Tree.get(data=m.group(0), schema='newick', preserve_underscores=True)
            tips = len(tr.leaf_nodes())
            if tips >= 2 and all(e.length is not None for e in tr.postorder_edge_iter() if e.tail_node):
                tr.calc_node_root_distances()
                hs = [n.root_distance for n in tr.leaf_nodes()]
                return tips, round(max(hs), 4), round(max(hs) - min(hs), 4)
            return tips, None, None
        except Exception:
            pass
    return None, None, None


def main():
    cache, trees, out = sys.argv[1:4]
    res = []
    for cid, src, mem, dest in SPEC:
        path = os.path.join(cache, cid, src)
        data = open(path, 'rb').read() if mem is None else member(path, mem)
        os.makedirs(os.path.join(trees, cid), exist_ok=True)
        open(os.path.join(trees, cid, dest), 'wb').write(data)
        tips, height, spread = (None, None, None)
        if not dest.endswith(('.ctl', '.csv', '.txt')):
            tips, height, spread = stats(data)
        res.append({'id': cid, 'file': dest, 'from': src + ('' if mem is None else ' > ' + mem),
                    'sha256': hashlib.sha256(data).hexdigest(), 'tips': tips, 'root_height': height,
                    'tip_spread': spread, 'bytes': len(data)})
        print(cid, dest, tips, height, spread)
    json.dump(res, open(out, 'w'), indent=1)


if __name__ == '__main__':
    main()
