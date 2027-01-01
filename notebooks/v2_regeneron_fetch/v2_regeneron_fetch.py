# plato v2 — T1 Regeneron 数据核实 kernel（仅下载 + 元数据/基因覆盖核实；不做任何分析/不改 v1）
# 数据：GSE314817 (mouse bulk, 28 tissues wo_muscle) / GSE314970 (rat bulk, 32 tissues wo_muscle)
# 输出：/kaggle/working/data/ 下两份 raw counts gz + 两份 series matrix；summary.json；design CSV；gene lists
import os, re, json, gzip, time, collections, csv
import requests

WORK = '/kaggle/working'
DATA = os.path.join(WORK, 'data')
os.makedirs(DATA, exist_ok=True)

URLS = {
    'mouse_counts': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/GSE314817/suppl/GSE314817_mouse_raw_counts_wo_muscle.txt.gz',
    'mouse_matrix': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/GSE314817/matrix/GSE314817_series_matrix.txt.gz',
    'rat_counts': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/GSE314970/suppl/GSE314970_rat_raw_counts_wo_muscle.txt.gz',
    'rat_matrix': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/GSE314970/matrix/GSE314970_series_matrix.txt.gz',
}

def fetch(name, url, out):
    if os.path.exists(out) and os.path.getsize(out) > 0:
        print('exists', name, os.path.getsize(out), flush=True)
        return out
    for attempt in range(5):
        try:
            t0 = time.time()
            with requests.get(url, stream=True, timeout=(20, 120)) as r:
                r.raise_for_status()
                tmp = out + '.part'
                with open(tmp, 'wb') as f:
                    for chunk in r.iter_content(1024 * 1024):
                        if chunk:
                            f.write(chunk)
                os.replace(tmp, out)
            print('downloaded', name, os.path.getsize(out), 'in %.1fs' % (time.time() - t0), flush=True)
            return out
        except Exception as e:
            print('retry', name, attempt, type(e).__name__, str(e)[:120], flush=True)
            time.sleep(3)
    raise RuntimeError('download failed: ' + name)

paths = {}
for name, url in URLS.items():
    paths[name] = fetch(name, url, os.path.join(DATA, os.path.basename(url)))

# ---------- design from series matrix ----------
def parse_design(matrix_gz):
    txt = gzip.open(matrix_gz, 'rt', encoding='utf-8', errors='replace').read()
    titles = re.findall(r'!Sample_title\t(.*)', txt)[0].split('\t')
    titles = [x.strip('"') for x in titles]
    geo = re.findall(r'!Sample_geo_accession\t(.*)', txt)[0].split('\t')
    recs = []
    for ti, gsm in zip(titles, geo):
        parts = ti.split('_')
        sex = parts[0]
        age = parts[-2]
        tissue = '_'.join(parts[1:-2])
        sid = parts[-1]
        recs.append({'sample_id': sid, 'gsm': gsm.strip('"'), 'tissue': tissue, 'age': age, 'sex': sex, 'title': ti})
    return recs

design = {}
for sp, key in [('mouse', 'mouse_matrix'), ('rat', 'rat_matrix')]:
    recs = parse_design(paths[key])
    design[sp] = recs
    out = os.path.join(WORK, 'design_%s.csv' % sp)
    with open(out, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=['sample_id', 'gsm', 'tissue', 'age', 'sex', 'title'])
        w.writeheader(); w.writerows(recs)
    print(sp, 'design n=', len(recs), 'tissues', len(set(r['tissue'] for r in recs)),
          'ages', sorted(set(r['age'] for r in recs), key=lambda x: int(x.split()[0])),
          'sexes', sorted(set(r['sex'] for r in recs)), flush=True)

# ---------- gene names from count matrices ----------
def scan_genes(counts_gz, design_recs):
    header = None
    genes = []
    n_lines = 0
    with gzip.open(counts_gz, 'rt', encoding='utf-8', errors='replace') as f:
        for line in f:
            if header is None:
                header = line.rstrip('\n').split('\t')
                continue
            if not line.strip():
                continue
            genes.append(line.split('\t', 1)[0].strip().strip('"'))
            n_lines += 1
    cols = [c.strip().strip('"') for c in header[1:]]
    meta_ids = set(r['sample_id'] for r in design_recs)
    col_set = set(cols)
    matched = len(col_set & meta_ids)
    return cols, genes, n_lines, matched, len(meta_ids)

res = {}
for sp, key in [('mouse', 'mouse_counts'), ('rat', 'rat_counts')]:
    cols, genes, n_lines, matched, nmeta = scan_genes(paths[key], design[sp])
    gset_cf = set(g.casefold() for g in genes)
    gset = set(genes)
    print(sp, 'counts: n_rows', n_lines, 'n_cols', len(cols), 'matched_sample_ids', matched, '/', nmeta,
          'n_genes', len(genes), flush=True)
    res[sp] = {'n_rows': n_lines, 'n_cols': len(cols), 'matched_ids': matched, 'n_meta': nmeta,
               'n_genes': len(genes), 'genes': genes, 'gset': gset, 'gset_cf': gset_cf}

AH = ['Ar', 'Efemp1', 'Sult1a1', 'Rbm3', 'Enpp1', 'Gnai1', 'Gstt3', 'Serpine2', 'Serpinb1a', 'Ehbp1l1', 'Dpy19l3', 'Grm8', 'Gsta2', 'Cygb', 'Cryl1', 'Scn1b', 'Mgst3', 'Sytl1', 'Zfp54', 'Hsf2bp', 'Ppp3cc', 'Blnk', 'Ighm', 'Pde1a', 'Rpp40', 'Clec4n', 'Cd36', 'Tbc1d4', 'Ncam2', 'Mfsd4b4', 'Zfp951', 'Crygn', 'Tmem189', 'D630033O11Rik', 'Osbpl3', 'Zfp979', 'Grid1', 'Serpina3m', 'S1pr5', 'Ccdc3', 'Dkk3', 'Slc22a27', 'Atp11a', 'Cd79a', 'Impg2', 'Bhlhe41', 'Zfp992', 'D130043K22Rik', 'Npr2', 'Adam11', 'Ntrk1', 'Fads6', 'Srebf1', 'Cidec', 'Ildr2', 'Zap70', 'Pigr', 'Slc3a1', 'Ntrk2', 'Olfm3', 'Slc16a7', 'Nfkbiz', 'Cln6', 'Prps2', 'Gab2', 'Rasa4', 'Zfp820', 'Cenpb', 'Lsp1', 'Plekhb1', 'Kcp', 'Ccdc171', 'Ifi27', 'Gstt1', 'Sucnr1', 'Olfml1', 'Bgn', 'Bmp2k', 'Gpx3', 'Pla2g15', 'Lbh', 'Ppif', 'Dock7', 'Sri', 'Dmrta1', 'Rasa3', 'Cebpe', 'Emp2', 'Hnrnpd', 'Oxct1', 'Agl', 'Parp3', 'Bhlhe40', 'Man2a1', 'Osbpl7', 'Fasn', 'Ltbp1', 'Rarres2', 'Ssbp4', 'Cerk', 'Tbc1d10a', 'Pde4d', 'Galk2', 'Nat8', 'Mvp', 'Tnfrsf19', 'Inf2', 'Parp10', 'Enpp6', 'Serpina7', 'Tiam2', 'Sorl1', 'Cpsf4', 'Mme', 'Ttc36', 'Ank3', 'Ppp1r9a', 'Lyz2', 'Fign', 'Mapt', 'Cpeb1', 'Ddx59', 'Arsa', 'A2ml1', 'Epb41l1', 'Pltp', 'Tstd1', 'Capg', 'Ttc8', 'Fancl', 'Tifa', 'Dcn', 'Vat1', 'Efhd2', 'Gnat1', 'Dhrs7', 'Gstp2', 'Fmn1', 'Klhdc7a', 'Tnfrsf21', 'Nqo1', 'Wfdc2', 'Cd22', 'Smad6', 'Mmp12', 'Lgals3', 'Gstt2', 'Limd2', 'Serpina6', 'Pde4c', 'H2-Q6', 'Gadd45a', 'Mgat4b', 'Hcls1', 'Hnmt', 'Pfkp', 'Mpeg1', 'Zkscan7', 'Igha', 'Cplane1', 'Galnt15', 'Acvr2b', 'Notch2', '1810010H24Rik', 'Tmem176b', 'Unc13b', 'Rnd2', 'Cd19', 'Ripor2', 'Gas6', 'Atp6v0d2', 'Anks4b', 'Pag1', 'Pbx1', 'Noct', 'Psmb8', 'Dsg1c', 'Anxa1', 'Gsta4', 'Arhgap26', 'Snhg11', 'Tmem176a', 'Cd37', 'Tmem71', 'Lilr4b', 'Hamp', 'Cdc42ep1', 'Plscr2', 'H2-Q1', 'Cyp46a1', 'Eepd1', 'Sema4d', 'Myo9a', 'Prkab1', 'Zfp982', 'Echdc3', 'Rras', 'Map3k8', 'Tlr13', 'Arhgef6', 'Fitm1', 'Vim', 'Jchain', 'Dntt', 'Bdnf', 'Gpnmb', 'Asrgl1', 'Abcd2', 'Akap7', 'Papln', 'Abcc9', 'Prss8', 'Selenbp1', 'Coro1a', 'Tgfbr2', 'Pou2f2', 'Shisa5', 'Ldlr', 'Wipf1', 'Slc2a2', 'Mid1ip1', 'Stk10', 'Selplg', 'Rragc', 'Ctsb', '2310039H08Rik', 'Amy1', 'Mpc1', 'Phf20', 'Gal3st1', 'Fam47e', 'Plekhm2', 'Ighg1', 'Cyth4', 'Gata2', 'Trim30d', 'Uox', 'Kank2', 'Rabgap1l', 'Fam219b', 'Zfp444', 'Zeb2', 'Coro7', 'Nudt19', 'Pip4k2a', 'Slc38a3', 'Pcdh11x', 'Prex1', 'Gpr137b-ps', 'Ap5s1', 'Ggt5', 'Gabra3', 'Lgals1', 'Efcab2', 'Gas7', 'Rasgrp2', 'Thrsp', 'Igkc', 'Ntn1', 'Nlrc5', 'Renbp', 'Sh3bgrl3', 'Tmem53', 'Galns', 'Bdh2', 'Cx3cr1', 'Adssl1', 'Ankrd12', 'Fzd1', 'Lmo7', 'Kalrn', 'Cpsf4l', 'Adamdec1', 'Tlcd1', 'Tollip', 'Apobec3', 'Rab11fip1', 'Ppm1a', 'Sult1c2', 'Slc2a4', 'Jade1', 'Il2rg', 'Ift27', 'Tox', 'Zyx', 'Tpd52l1', 'Polm', 'Enpep', 'Dhcr24', 'Fam53b', 'Cd84', 'C3ar1', 'Sqor', 'Dennd1a', 'Clstn1', 'Tap2', 'Inpp5b', 'Il10ra', 'Tspyl4', 'Ednra']
AL = ['Slc39a4', 'Selenbp2', '4833411C07Rik', 'Serpina3k', 'Ces4a', '4732465J04Rik', 'Cdh1', 'Igfbp1', 'Ugt2b38', 'Fkbp11', 'Hsd17b2', 'Serpina1e', 'Slc16a6', 'Peg3', 'Tspan33', 'C330002G04Rik', 'Nme1', 'Slco1a1', 'Hao1', 'Trp53inp2', 'Gstp1', 'Apom', 'Dio1', 'Cyp4a12b', 'Cyp4a12a', 'Cspg5', 'Ces3a', 'Hsd3b5', 'Ugt2b1', 'Keg1', 'Mup3', 'Mbl1', 'Chrna2', 'C8b', 'Mup2', 'F11', 'Dynll1', 'Car2', 'Cyp4v3', 'Prok1', 'Pitx3', 'Hacd1', 'C9', 'Crot', 'Elovl3', 'Tspan7', 'Chid1', 'Fam25c', 'Adh6-ps1', 'Acsl1', 'Appl1', 'Prdx4', 'Ncbp2', 'Pxmp4', 'Shld2', 'Comt', 'Adck5', 'Higd1a', 'Cyp2d40', 'Aadac', 'Tcf24', 'Mup7', 'Ndrg1', 'Cops7b', 'Acnat1', 'Aadat', 'Myl9', 'Ablim3', 'Tceal8', 'Car14', 'Pde9a', 'Ces3b', 'Pllp', 'Glt28d2', 'Gin1', 'Nfil3', 'Abcg2', 'Atp5g1', 'Mup14', 'Slc22a28', '9630013D21Rik', 'Ube2u', 'Lztfl1', 'Mug1', 'Eps8l2', 'Nhsl1', 'Creb3l3', 'Angptl4', 'Mup11', 'Ccng2', 'Osgin1', 'Nlrp12', 'Slc22a30', 'Pcp4l1', 'Cdkn2c', 'Hacl1', 'Nop10', 'Arntl', 'Slc17a3', 'Bri3bp', 'Serpinh1', 'Hax1', 'Memo1', 'Insig2', 'Wipi1', 'Rnf144b', 'Cyp4a32', 'Ppib', 'AI463229', 'Cyp4a31', 'Inhbc', 'Ypel2', 'Cmtm6', 'Slc45a3', 'Aox3', 'Cib1', 'Serpina9', 'Trir', 'Nop16', 'AI506816', 'Irf6', 'Cul2', 'Fabp1', 'Hamp2', 'Ahsg', 'Slc22a7', 'Ugt2b37', 'Mup15', 'Rarres1', 'Clpx', 'Cry1', 'Sparc', 'Hsp90aa1', 'Avpr1a', 'Abhd5', 'Crp', 'Acot8', 'Zfand6', 'Cldn1', 'Lifr', 'Sdf2l1', 'Desi2', 'Mfsd4b3', 'Oit3', 'Hsph1', 'Nid2', 'Rangap1', 'Mthfd2', 'Nudt7', 'Camkk2', 'Upf3b', 'Ethe1', 'Eln', 'Pdilt', 'Spp2', 'Ces2c', 'Mup18', 'Sgsm3', 'Nup62', 'Ccdc162', 'Fgd6', 'Chka', 'Flvcr1', 'Cyp39a1', 'Odf3b', 'Acox3', 'Them4', 'Cda', 'Eif4ebp3', 'B430010I23Rik', 'E2f8', 'Vhl', 'Zfp101', 'Tent5a', 'Chchd7', 'Hspe1', 'Inhba', 'Lama3', 'Clock', 'Rbpms', 'Flrt1', 'P3h1', 'Serpina1a', 'Cpeb2', 'Fut8', 'Mal2', 'D030056L22Rik', 'Lbhd1', 'Srd5a1', 'Cox6a1', 'Sec61g', 'Lad1', 'Snhg6', 'Slc16a1', '4932438A13Rik', 'Trim37', 'Tmem147', 'Slc25a33', 'Ahctf1', 'Meis1', 'Vmp1', 'Acot1', 'Asap2', 'Cyp2c40', 'Znrf2', 'Pfn2', 'Ccnf', 'Cyp2c68', 'Egfr', 'Cyp7b1', 'Nt5e', 'Josd2', 'Slc25a30', 'Ddc', 'Ndufc1', 'Mkks', 'Tsc22d3', 'G6pc', 'Spon2', 'Arl4a', 'Slc26a10', 'B3galt1', 'Igfals', 'Mthfr', 'Ndufaf2', 'Gpx1', 'Sco2', 'St5', 'Ptgr1', 'Qpct', 'Qsox1', 'Enho', 'D230025D16Rik', 'Cd276', 'Mtch2', 'Tmem160', 'Col3a1', 'Ahsa2', 'Lum', 'Sccpdh', 'Derl3', 'Alg3', 'Pnrc1', 'Myo1e', 'Rpusd3', 'Creld1', 'Ncoa5', 'Paqr9', 'Mup16', 'Wrnip1', 'Ndufa13', 'Dnmt3b', 'Alg8', 'Smagp', 'Lmbr1l', 'Serpina4-ps1', 'Scp2', 'Ctsf', 'Nectin2', 'Ndufa12', 'Rbm12b2', 'Pigf', 'Ston2', 'Jam2', 'Cyp4a10', 'Inmt', 'Serpina11', 'Ndufa4', 'Ndufb3', 'Ahsa1', 'Nucb2', 'Rab30', 'Sntg2', 'Reep5', 'Hist1h2bc', 'Amacr', '4930594M22Rik', 'Lgals4', 'Zfyve1', 'Epb41l4b', 'Nedd4l', 'Uqcrh', 'Ubxn1', 'Thap1', 'Olfr1033', 'B3gat3', 'Fgg', 'Csnk2b', 'Grb10', 'Timm13', 'Ndufb2', 'Cox7b', 'Kctd15', 'Ssr4', 'Tceal9', 'Creld2', 'Fxyd1', 'Fgf21', 'Atp5mpl', 'Ndufa1']
RAT_MAP = {'2310039H08Rik': [], '1810010H24Rik': [], 'A2ml1': [], '4932438A13Rik': [], 'Aadac': [], 'Aadat': [], 'Abcd2': [], 'Abcc9': [], 'Abcg2': [], 'Ablim3': [], 'Abhd5': [], 'Acot1': [], 'Acot8': [], 'Acnat1': [], 'Acvr2b': [], 'Acox3': [], 'Adam11': [], 'Acsl1': [], 'Adamdec1': [], 'Adssl1': [], 'Adck5': [], 'Agl': [], 'Ahsa2': [], 'Ahsa1': [], 'Akap7': [], 'Ahctf1': [], 'Ahsg': [], 'Alg8': [], 'Amy1': [], 'Amacr': [], 'Alg3': [], 'Angptl4': [], 'Ankrd12': [], 'Ank3': [], 'Anxa1': [], 'Anks4b': [], 'Aox3': [], 'Ap5s1': [], 'Apom': [], 'Appl1': [], 'Apobec3': [], 'Ar': [], 'Arhgap26': [], 'Arl4a': [], 'Arhgef6': [], 'Arntl': [], 'Arsa': [], 'Asap2': [], 'Asrgl1': [], 'Atp5mpl': [], 'Atp5g1': [], 'Atp11a': [], 'B3galt1': [], 'Atp6v0d2': [], 'Avpr1a': [], 'Bdnf': [], 'Bdh2': [], 'Bhlhe40': [], 'Bhlhe41': [], 'Blnk': [], 'Bri3bp': [], 'Bgn': [], 'Bmp2k': [], 'C3ar1': [], 'C8b': [], 'C9': [], 'Camkk2': [], 'Car14': [], 'Capg': [], 'Ccdc162': [], 'Car2': [], 'Ccnf': [], 'Ccdc3': [], 'Ccdc171': [], 'Ccng2': [], 'Cd22': [], 'Cd276': [], 'Cd19': [], 'Cd36': [], 'Cd84': [], 'Cd37': [], 'Cda': [], 'Cdc42ep1': [], 'Cdkn2c': [], 'Cd79a': [], 'Cerk': [], 'Cenpb': [], 'Cdh1': [], 'Cebpe': [], 'Ces4a': [], 'Ces2c': [], 'Chid1': [], 'Chchd7': [], 'Chrna2': [], 'Chka': [], 'Cib1': [], 'Clec4n': [], 'Cln6': [], 'Cidec': [], 'Cldn1': [], 'Clstn1': [], 'Clpx': [], 'Cmtm6': [], 'Cops7b': [], 'Col3a1': [], 'Clock': [], 'Comt': [], 'Coro1a': [], 'Cox6a1': [], 'Coro7': [], 'Cpeb2': [], 'Cox7b': [], 'Cplane1': [], 'Cpsf4': [], 'Cpeb1': [], 'Cpsf4l': [], 'Creld2': [], 'Creb3l3': [], 'Creld1': [], 'Cry1': [], 'Crot': [], 'Crp': [], 'Cryl1': [], 'Csnk2b': [], 'Crygn': [], 'Ctsb': [], 'Cul2': [], 'Ctsf': [], 'Cx3cr1': [], 'Cspg5': [], 'Cygb': [], 'Cyp2c68': [], 'Cyp39a1': [], 'Cyp2d40': [], 'Cyp2c40': [], 'Cyp46a1': [], 'Cyp4a31': [], 'Cyp4a12a': [], 'Cyp4a12b': [], 'Cyp4a10': [], 'Cyp7b1': [], 'Cyth4': [], 'Cyp4a32': [], 'Cyp4v3': [], 'D030056L22Rik': [], 'D130043K22Rik': [], 'D230025D16Rik': [], 'Dcn': [], 'Ddc': [], 'Dennd1a': [], 'Ddx59': [], 'Desi2': [], 'Derl3': [], 'Dhcr24': [], 'Dhrs7': [], 'Dio1': [], 'Dkk3': [], 'Dntt': [], 'Dnmt3b': [], 'Dock7': [], 'Dpy19l3': [], 'Dmrta1': [], 'Dsg1c': [], 'E2f8': [], 'Dynll1': [], 'Echdc3': [], 'Efcab2': [], 'Efemp1': [], 'Eepd1': [], 'Egfr': [], 'Efhd2': [], 'Ednra': [], 'Ehbp1l1': [], 'Eln': [], 'Eif4ebp3': [], 'Enho': [], 'Emp2': [], 'Enpep': [], 'Enpp1': [], 'Elovl3': [], 'Enpp6': [], 'Epb41l1': [], 'Ethe1': [], 'Eps8l2': [], 'Epb41l4b': [], 'Fabp1': [], 'Fads6': [], 'Fam219b': [], 'F11': [], 'Fam47e': [], 'Fam53b': [], 'Fam25c': [], 'Fancl': [], 'Fgg': [], 'Fasn': [], 'Fgd6': [], 'Fgf21': [], 'Fitm1': [], 'Fign': [], 'Flrt1': [], 'Flvcr1': [], 'Fut8': [], 'Fmn1': [], 'Fxyd1': [], 'G6pc': [], 'Gabra3': [], 'Gadd45a': [], 'Gab2': [], 'Fzd1': [], 'Gal3st1': [], 'Galk2': [], 'Galns': [], 'Galnt15': [], 'Gas7': [], 'Gata2': [], 'Glt28d2': [], 'Gas6': [], 'Ggt5': [], 'Gin1': [], 'Gnat1': [], 'Gpnmb': [], 'Gnai1': [], 'Gpx1': [], 'Gpx3': [], 'Grb10': [], 'Grid1': [], 'Grm8': [], 'Gsta2': [], 'Gstp1': [], 'Gsta4': [], 'Gstt1': [], 'Gstp2': [], 'H2-Q1': [], 'Gstt2': [], 'H2-Q6': [], 'Gstt3': [], 'Hacd1': [], 'Hao1': [], 'Hamp2': [], 'Hamp': [], 'Hcls1': [], 'Hacl1': [], 'Higd1a': [], 'Hax1': [], 'Hsd17b2': [], 'Hnmt': [], 'Hsd3b5': [], 'Hsf2bp': [], 'Hsp90aa1': [], 'Hspe1': [], 'Hnrnpd': [], 'Igfals': [], 'Ift27': [], 'Hsph1': [], 'Igfbp1': [], 'Ifi27': [], 'Il10ra': [], 'Igkc': [], 'Ighm': [], 'Il2rg': [], 'Impg2': [], 'Inf2': [], 'Inmt': [], 'Inhba': [], 'Inhbc': [], 'Ildr2': [], 'Jade1': [], 'Irf6': [], 'Inpp5b': [], 'Insig2': [], 'Josd2': [], 'Jchain': [], 'Kank2': [], 'Jam2': [], 'Kcp': [], 'Kctd15': [], 'Keg1': [], 'Kalrn': [], 'Lad1': [], 'Lbh': [], 'Klhdc7a': [], 'Lama3': [], 'Ldlr': [], 'Lgals1': [], 'Lgals3': [], 'Lilr4b': [], 'Lifr': [], 'Lgals4': [], 'Limd2': [], 'Ltbp1': [], 'Lmbr1l': [], 'Lsp1': [], 'Lmo7': [], 'Mal2': [], 'Lum': [], 'Lztfl1': [], 'Map3k8': [], 'Lyz2': [], 'Man2a1': [], 'Mapt': [], 'Meis1': [], 'Mbl1': [], 'Memo1': [], 'Mfsd4b4': [], 'Mid1ip1': [], 'Mkks': [], 'Mgst3': [], 'Mme': [], 'Mpc1': [], 'Mgat4b': [], 'Mtch2': [], 'Mthfd2': [], 'Mmp12': [], 'Mpeg1': [], 'Mug1': [], 'Mup11': [], 'Mup14': [], 'Mup15': [], 'Mup16': [], 'Mup18': [], 'Mthfr': [], 'Mup2': [], 'Mup3': [], 'Mup7': [], 'Myo1e': [], 'Mvp': [], 'Myl9': [], 'Myo9a': [], 'Ncbp2': [], 'Ncam2': [], 'Nat8': [], 'Ncoa5': [], 'Ndufa1': [], 'Ndufa13': [], 'Ndufa12': [], 'Ndufa4': [], 'Ndrg1': [], 'Ndufaf2': [], 'Ndufb2': [], 'Ndufc1': [], 'Ndufb3': [], 'Nectin2': [], 'Nfil3': [], 'Nhsl1': [], 'Nfkbiz': [], 'Nedd4l': [], 'Nid2': [], 'Nlrp12': [], 'Noct': [], 'Nlrc5': [], 'Nme1': [], 'Nop10': [], 'Nop16': [], 'Nqo1': [], 'Notch2': [], 'Nt5e': [], 'Npr2': [], 'Ntrk1': [], 'Ntn1': [], 'Nudt19': [], 'Nucb2': [], 'Ntrk2': [], 'Nudt7': [], 'Oit3': [], 'Nup62': [], 'Odf3b': [], 'Osbpl3': [], 'Olfml1': [], 'Olfr1033': [], 'Osgin1': [], 'Olfm3': [], 'Osbpl7': [], 'P3h1': [], 'Paqr9': [], 'Pag1': [], 'Oxct1': [], 'Papln': [], 'Parp10': [], 'Pbx1': [], 'Pde1a': [], 'Pcdh11x': [], 'Pcp4l1': [], 'Pde4c': [], 'Pdilt': [], 'Pde4d': [], 'Peg3': [], 'Pde9a': [], 'Pfkp': [], 'Pigf': [], 'Pfn2': [], 'Phf20': [], 'Pigr': [], 'Pitx3': [], 'Pip4k2a': [], 'Parp3': [], 'Plekhm2': [], 'Pllp': [], 'Plscr2': [], 'Plekhb1': [], 'Pla2g15': [], 'Pou2f2': [], 'Pltp': [], 'Pnrc1': [], 'Ppif': [], 'Ppib': [], 'Polm': [], 'Ppp3cc': [], 'Ppm1a': [], 'Prdx4': [], 'Ppp1r9a': [], 'Prex1': [], 'Prok1': [], 'Prps2': [], 'Prkab1': [], 'Ptgr1': [], 'Prss8': [], 'Pxmp4': [], 'Psmb8': [], 'Rab11fip1': [], 'Rab30': [], 'Qsox1': [], 'Rangap1': [], 'Rabgap1l': [], 'Rarres1': [], 'Rasa3': [], 'Rasa4': [], 'Qpct': [], 'Rasgrp2': [], 'Rarres2': [], 'Rbm3': [], 'Rbm12b2': [], 'Renbp': [], 'Reep5': [], 'Rbpms': [], 'Rnd2': [], 'Rpp40': [], 'Rpusd3': [], 'Ripor2': [], 'Rnf144b': [], 'Rras': [], 'Rragc': [], 'S1pr5': [], 'Sccpdh': [], 'Scn1b': [], 'Scp2': [], 'Selenbp1': [], 'Selplg': [], 'Sdf2l1': [], 'Sec61g': [], 'Selenbp2': [], 'Sema4d': [], 'Serpina3k': [], 'Serpina1e': [], 'Serpina3m': [], 'Serpina11': [], 'Serpina1a': [], 'Serpina6': [], 'Serpina7': [], 'Serpinb1a': [], 'Serpinh1': [], 'Serpina9': [], 'Sgsm3': [], 'Shisa5': [], 'Sh3bgrl3': [], 'Serpine2': [], 'Shld2': [], 'Slc16a7': [], 'Slc16a1': [], 'Slc22a27': [], 'Slc16a6': [], 'Slc22a28': [], 'Slc17a3': [], 'Slc22a30': [], 'Slc25a30': [], 'Slc22a7': [], 'Slc25a33': [], 'Slc26a10': [], 'Slc2a2': [], 'Slc2a4': [], 'Slc3a1': [], 'Slc38a3': [], 'Slco1a1': [], 'Slc45a3': [], 'Smad6': [], 'Smagp': [], 'Slc39a4': [], 'Sorl1': [], 'Sntg2': [], 'Sparc': [], 'Sqor': [], 'Spp2': [], 'Spon2': [], 'Sri': [], 'Ssbp4': [], 'Srebf1': [], 'Ssr4': [], 'Srd5a1': [], 'Stk10': [], 'St5': [], 'Sult1c2': [], 'Sucnr1': [], 'Sytl1': [], 'Sult1a1': [], 'Tap2': [], 'Ston2': [], 'Tbc1d4': [], 'Tceal9': [], 'Tceal8': [], 'Tbc1d10a': [], 'Tcf24': [], 'Tent5a': [], 'Thap1': [], 'Tgfbr2': [], 'Them4': [], 'Tifa': [], 'Tiam2': [], 'Thrsp': [], 'Tmem147': [], 'Tlcd1': [], 'Tmem176a': [], 'Tmem160': [], 'Timm13': [], 'Tmem53': [], 'Tmem176b': [], 'Tmem71': [], 'Tmem189': [], 'Tnfrsf21': [], 'Tox': [], 'Tollip': [], 'Tpd52l1': [], 'Tnfrsf19': [], 'Trim37': [], 'Trim30d': [], 'Tsc22d3': [], 'Trp53inp2': [], 'Trir': [], 'Tspan7': [], 'Tspyl4': [], 'Ttc36': [], 'Tstd1': [], 'Tspan33': [], 'Ubxn1': [], 'Ugt2b1': [], 'Ttc8': [], 'Ugt2b38': [], 'Ube2u': [], 'Ugt2b37': [], 'Uox': [], 'Unc13b': [], 'Uqcrh': [], 'Vat1': [], 'Vim': [], 'Vhl': [], 'Wfdc2': [], 'Upf3b': [], 'Wipf1': [], 'Vmp1': [], 'Wrnip1': [], 'Wipi1': [], 'Ypel2': [], 'Zfp101': [], 'Zap70': [], 'Zeb2': [], 'Zfp444': [], 'Zfand6': [], 'Zfp979': [], 'Zfp992': [], 'Zfp951': [], 'Zfyve1': [], 'Zkscan7': [], 'Znrf2': []}

# mouse coverage
mg = res['mouse']
hi_m = [g for g in AH if g in mg['gset'] or g.casefold() in mg['gset_cf']]
lo_m = [g for g in AL if g in mg['gset'] or g.casefold() in mg['gset_cf']]
print('mouse panel coverage: aging_high', len(hi_m), '/300; aging_low', len(lo_m), '/300', flush=True)

# rat coverage: ortholog symbol present in rat matrix
rg = res['rat']
rat_present_cf = rg['gset_cf']
hi_r = []
lo_r = []
for g in AH:
    syms = RAT_MAP.get(g, [])
    if any(s.casefold() in rat_present_cf for s in syms):
        hi_r.append(g)
for g in AL:
    syms = RAT_MAP.get(g, [])
    if any(s.casefold() in rat_present_cf for s in syms):
        lo_r.append(g)
# direct symbol casefold overlap for reference
hi_r_direct = [g for g in AH if g.casefold() in rat_present_cf]
lo_r_direct = [g for g in AL if g.casefold() in rat_present_cf]
print('rat panel coverage (ortholog symbol in matrix): aging_high', len(hi_r), '/300; aging_low', len(lo_r), '/300', flush=True)
print('rat panel coverage (direct symbol match): aging_high', len(hi_r_direct), '/300; aging_low', len(lo_r_direct), '/300', flush=True)

summary = {
    'mouse': {k: res['mouse'][k] for k in ['n_rows', 'n_cols', 'matched_ids', 'n_meta', 'n_genes']},
    'rat': {k: res['rat'][k] for k in ['n_rows', 'n_cols', 'matched_ids', 'n_meta', 'n_genes']},
    'mouse_panel': {'aging_high': len(hi_m), 'aging_low': len(lo_m)},
    'rat_panel_ortholog': {'aging_high': len(hi_r), 'aging_low': len(lo_r)},
    'rat_panel_direct': {'aging_high': len(hi_r_direct), 'aging_low': len(lo_r_direct)},
    'rat_missing_high': [g for g in AH if g not in hi_r],
    'rat_missing_low': [g for g in AL if g not in lo_r],
}
with open(os.path.join(WORK, 'v2_regeneron_fetch_summary.json'), 'w', encoding='utf-8') as f:
    json.dump(summary, f, ensure_ascii=False, indent=1)
with open(os.path.join(WORK, 'genes_mouse.txt'), 'w', encoding='utf-8') as f:
    f.write('\n'.join(res['mouse']['genes']))
with open(os.path.join(WORK, 'genes_rat.txt'), 'w', encoding='utf-8') as f:
    f.write('\n'.join(res['rat']['genes']))
print('DONE', json.dumps({k: v for k, v in summary.items() if not isinstance(v, list)}), flush=True)
