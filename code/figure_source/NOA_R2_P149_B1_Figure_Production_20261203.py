#!/usr/bin/env python3
"""Reproduce NOA R2 figures 1 and 3 and S2 Fig from the authenticated P148_B archive.
Fig2 is copied without change. No statistical or single-cell model is rerun.
Usage: python3 script.py P148_B_Figure_Source_And_Specificity_20261203.zip OUTPUT_DIRECTORY
Requires pandas, numpy, matplotlib, Pillow. SVG text remains editable.
"""
import argparse, io, json, hashlib, zipfile, shutil
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, FancyArrowPatch, Patch
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
from matplotlib.cm import ScalarMappable
from PIL import Image

H='da7642358ed349169b1d59fddfc4525cabf02437a72e40b411440a85c6eeb6f2'
D=lambda b:hashlib.sha256(b).hexdigest()
A5=['germ_cell','somatic_stromal','somatic_Sertoli','immune_myeloid','vascular_endothelial']
A7=['spermatogonia_early_germ_cell','meiotic_spermatocyte','meiotic_postmeiotic_transition_germ_cell','round_elongating_spermatid','spermatid_flagellar_germ_cell','elongating_late_spermatid']
P=A5+A7
PN=['Germ cell','Stromal','Sertoli','Immune-myeloid','Endothelial','Early germ cell','Meiotic spermatocyte*','Meiotic-postmeiotic','Round-elongating','Spermatid flagellar','Elongating-late']
# Exact source labels are preserved in the crosswalk and source table.
STATES=[
('spermatogonia_early_germ_cell','Spermatogonia / early germ cell'),
('meiotic_spermatocyte','Meiotic spermatocyte'),
('meiotic_postmeiotic_germ_cell','Meiotic / postmeiotic germ cell'),
('meiotic_postmeiotic_transition_germ_cell','Meiotic-postmeiotic transition'),
('postmeiotic_round_spermatid','Postmeiotic round spermatid'),
('round_spermatid','Round spermatid'),
('round_spermatid_like_germ_cell','Round spermatid-like germ cell'),
('round_elongating_spermatid','Round-elongating spermatid'),
('postmeiotic_spermatid_biased_germ_cell','Postmeiotic spermatid-biased'),
('spermatid_flagellar_germ_cell','Spermatid flagellar germ cell'),
('elongating_late_spermatid','Elongating-late spermatid'),
('late_spermatid','Late spermatid'),
('round_late_spermatid_with_erythroid_signal','Round/late spermatid (erythroid signal)'),
('Sertoli_cell_like','Sertoli-like'),
('Sertoli_or_testicular_epithelial_secretory','Sertoli / testicular epithelial-secretory'),
('Leydig_cell','Leydig cell'),
('fibroblast_stromal','Fibroblast stromal'),
('fibroblast_ECM_stromal','Fibroblast ECM stromal'),
('peritubular_myoid_contractile_stromal','Peritubular myoid-contractile stromal'),
('peritubular_myoid_smooth_muscle','Peritubular myoid-smooth muscle'),
('pericyte_peritubular_smooth_muscle','Pericyte / peritubular smooth muscle'),
('endothelial_cell','Endothelial cell'),
('inflammatory_macrophage_monocyte','Macrophage / monocyte (inflammatory)'),
('macrophage','Macrophage'),
('mast_cell','Mast cell'),
('T_NK_cell','T / NK cell'),
('AZFa_enriched_peritubular_fibroblast_stromal','AZFa-enriched peritubular fibroblast'),
('AZFa_enriched_fibroblast_ECM_stromal','AZFa-enriched fibroblast ECM'),
('KS_enriched_fibroblast_stromal_Leydig_Sertoli_mixed','KS-enriched mixed somatic')]
MAJOR=['germ_cell','somatic_Sertoli','somatic_Leydig','somatic_stromal','somatic_mixed','vascular_endothelial','vascular_mural_stromal','immune_myeloid','immune_lymphoid','immune_mast']
ML=['Germ cells','Sertoli','Leydig','Stromal','Mixed somatic','Endothelial','Mural / vascular stromal','Myeloid','Lymphoid','Mast']
# RGB sampled from solid interiors of the corresponding Fig2B legend keys (the archived TIFF).
PAL=dict(zip(['germ_cell','immune_lymphoid','immune_mast','immune_myeloid','somatic_Leydig','somatic_mixed','somatic_Sertoli','somatic_stromal','vascular_endothelial','vascular_mural_stromal'],['#F9766E','#D89000','#A3A601','#39B600','#00BF7C','#00BFC4','#00B0F6','#9490FF','#E86BF3','#FF62BD']))
plt.rcParams.update({'font.family':'Liberation Sans','font.size':8,'svg.fonttype':'none','axes.unicode_minus':True,'figure.facecolor':'white','savefig.facecolor':'white','text.color':'#20262c','axes.labelcolor':'#20262c','xtick.color':'#20262c','ytick.color':'#20262c'})

def save(fig,stem,out):
    fig.savefig(out/(stem+'.svg'))
    raw=io.BytesIO();fig.savefig(raw,format='png',dpi=600);raw.seek(0)
    im=Image.open(raw).convert('RGB'); im.save(out/(stem+'.tif'),compression='tiff_lzw',dpi=(600,600));
    fig.savefig(out/(stem+'.png'),dpi=1200)
    fig.savefig(out/(stem+'_preview.png'),dpi=150)
    plt.close(fig)
    with Image.open(out/(stem+'.tif')) as x:
        assert x.mode=='RGB' and x.n_frames==1 and x.info['dpi']==(600.,600.) and x.width<=4500 and x.height<=5250 and x.tag_v2[259]==5
    assert (out/(stem+'.tif')).stat().st_size<10_000_000

def figure1(out):
    f=plt.figure(figsize=(7.5,7.2));ax=f.add_axes([0,0,1,1]);ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
    def block(x,y,w,h,letter,heading,lines,fill='#eff6f6',head='#166d76'):
        ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.005,rounding_size=0.013',edgecolor='#94aab1',facecolor=fill,lw=.8))
        ax.add_patch(Rectangle((x,y+h-.048),w,.048,color=head,lw=0))
        ax.text(x+.015,y+h-.024,letter,fontsize=11,weight='bold',color='white',va='center')
        ax.text(x+.05,y+h-.024,heading,fontsize=10,weight='bold',color='white',va='center')
        for i,(line,bold) in enumerate(lines):ax.text(x+.018,y+h-.077-i*.035,line,fontsize=9.3,weight='bold' if bold else 'normal',va='center')
    def arrow(a,b,c='#166d76'):
        ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=10,lw=1.25,color=c,shrinkA=0,shrinkB=0))
    block(.035,.815,.93,.152,'A','Single-cell reference: GSE149512', [('50,685 retained cells from 11 adult samples',True),('Adult-normal reference: 16,688 cells from four donors',False)])
    arrow((.5,.812),(.5,.778))
    block(.035,.587,.93,.185,'B','Donor-aware signature derivation', [('Adult-normal: five major-compartment and six maturation programmes',True),('100 genes each; five primary maturation programmes and one exploratory',False),('Historical 10 major and 29 refined signatures: secondary context',False)])
    arrow((.5,.584),(.5,.549))
    block(.035,.385,.93,.158,'C','Cross-platform projection', [('Conservative gene-identifier harmonization; mean gene-wise z-scores',True),('Exact-name and extended mapping; reference QC and RNA-seq TPM sensitivity',False)])
    ax.plot([.5,.5],[.382,.355],color='#465a67',lw=1.25);ax.plot([.26,.74],[.355,.355],color='#465a67',lw=1.25);arrow((.26,.355),(.26,.319),'#3b628e');arrow((.74,.355),(.74,.319),'#76598d')
    block(.035,.081,.45,.235,'D','GSE216907 | RNA-seq',[('8 NOA; 6 heterogeneous comparators',True),('OA 2; varicocele 2; commercial-normal 2',False),('Exact rank-sum permutation tests',False),('Mean differences and 95% CIs',False),('Comparator sensitivity: exploratory',False)],'#edf2f8','#3b628e')
    block(.515,.081,.45,.235,'E','GSE45885 | Histology',[('31 samples; 7 SCOS',True),('Excluding SCOS: 24; arrest only: 20',False),('Full spermatogenesis: 4',False),('Rank, categorical and adjusted analyses',False),('Distinct BH correction families',False)],'#f3eff7','#76598d')
    ax.text(.035,.047,'Scores describe relative expression programmes, not cell fractions or cell-intrinsic dysfunction.',fontsize=8.5,va='center')
    save(f,'Fig1',out)

def figure3(g,out):
    st=g[g.annotation_level=='refined_cell_type']; order=[a for a,b in STATES]; assert set(order)==set(st.cell_type) and len(order)==29
    p=st.pivot(index='cell_type',columns='programme',values='donor_equal_mean').loc[order,P]
    support=st[st.programme=='germ_cell'].set_index('cell_type').loc[order]
    f=plt.figure(figsize=(7.5,8.65));
    # Common row ordering and dimensions; separate score scales are explicitly labelled.
    left=.33; bottom=.116; height=.652; wa=.234; gap=.028; wb=.280
    axes=[f.add_axes([left,bottom,wa,height]),f.add_axes([left+wa+gap,bottom,wb,height])]
    norms=[TwoSlopeNorm(vmin=-.55,vcenter=0,vmax=6.1),TwoSlopeNorm(vmin=-.40,vcenter=0,vmax=1.6)]
    cmap=LinearSegmentedColormap.from_list('blue_neutral_red',['#2864a3','#f7f7f5','#b13b40']);
    for idx,(ax,progs,norm) in enumerate(zip(axes,[A5,A7],norms)):
        xx=p[progs].to_numpy();assert np.nanmin(xx)>=norm.vmin and np.nanmax(xx)<=norm.vmax
        ax.set(xlim=(0,len(progs)),ylim=(29,0));ax.set_axis_off()
        for i in range(29):
            for j in range(len(progs)):
                v=xx[i,j]
                fc='#dcdcdc' if np.isnan(v) else cmap(norm(v));
                ax.add_patch(Rectangle((j,i),1,1,facecolor=fc,edgecolor='white',lw=.35))
                if np.isfinite(v):
                    r,b_,c=fc[:3]; light=.2126*r+.7152*b_+.0722*c
                    ax.text(j+.5,i+.5,f'{(0 if abs(v)<.005 else v):.2f}',fontsize=8,ha='center',va='center',color='white' if light<.48 else '#20262c')
                else:ax.text(j+.5,i+.5,'NA',fontsize=8,ha='center',va='center',color='#575757')
        for y in [13,16,21,22,26]:ax.plot([0,len(progs)],[y,y],color='#576470',lw=.6)
        for j,label in enumerate(PN[:5] if idx==0 else PN[5:]):
            ax.text(j+.5,-.25,label,rotation=68,rotation_mode='anchor',fontsize=8,ha='left',va='bottom',clip_on=False)
        f.text(ax.get_position().x0,.948,('A  Compartment scores' if idx==0 else 'B  Maturation scores'),fontsize=10,weight='bold',va='top')
        bar=f.add_axes([ax.get_position().x0,.073,ax.get_position().width,.014]);cb=f.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=bar,orientation='horizontal',ticks=([-0.55,0,3,6] if idx==0 else [-.4,0,.8,1.6]));cb.ax.tick_params(labelsize=8,length=2,pad=2);cb.ax.set_xticklabels(['−0.55','0','3','6'] if idx==0 else ['−0.4','0','0.8','1.6']);cb.outline.set_linewidth(.4);cb.solids.set_rasterized(False)
    # Row labels and donor support are drawn in figure coordinates; row labels are source-preserving abbreviations.
    f.text(.015,.80,'Annotated cell state',fontsize=9,weight='bold')
    f.text(.938,.80,'Cells',fontsize=8,weight='bold',ha='right');f.text(.994,.80,'Donors',fontsize=8,weight='bold',ha='right')
    for i,(key,label) in enumerate(STATES):
        y=bottom+height*(1-(i+.5)/29)
        f.text(left-.009,y,label,fontsize=8,va='center',ha='right',color='#20262c' if support.loc[key,'represented_donors']>=2 else '#666666')
        f.text(.938,y,f"{int(support.loc[key,'total_cells']):,}",fontsize=8,ha='right',va='center')
        f.text(.976,y,str(int(support.loc[key,'represented_donors'])),fontsize=8,ha='center',va='center')
    f.text(.015,.026,'Equal-weight donor means of mean gene-wise z-scores; separate colour scales for A and B.',fontsize=8)
    f.text(.015,.011,'NA: no adult-normal cells. Grey row labels: fewer than two donors. *Exploratory programme.',fontsize=8)
    save(f,'Fig3',out)
    pd.DataFrame(STATES,columns=['source_cell_type','figure_label']).to_csv(out/'Fig3_Label_Crosswalk.tsv',sep='\t',index=False)
    # Include full numerical inputs, including the 10 major-compartment summaries not displayed in Fig3.
    g.to_csv(out/'Fig3_All_Specificity_Summaries.tsv',sep='\t',index=False,na_rep='NA')

def figureS2(c,z,out):
    nested=zipfile.ZipFile(io.BytesIO(z.read('R1_frozen_assets/S1_Data.zip')))
    old=pd.read_csv(io.BytesIO(nested.read('S2Fig_sample_counts.tsv')),sep='\t').set_index('sample_id')
    oldpct=pd.read_csv(io.BytesIO(nested.read('S2Fig_sample_percentages.tsv')),sep='\t').set_index('sample_id')
    ids=old.index.tolist(); wide=c.pivot(index='sample_id',columns='major_compartment',values='cells').loc[ids,MAJOR]
    assert (old.loc[ids,MAJOR].to_numpy()==wide.to_numpy()).all() and (wide.sum(axis=1)==old.qc_captured_cells).all()
    pct=wide.div(wide.sum(axis=1),axis=0)*100
    assert np.max(np.abs(pct.to_numpy()-oldpct.loc[ids,['percent_'+k for k in MAJOR]].to_numpy()))<1e-7
    pos=np.array([0,1,2,3,4.65,5.65,6.65,8.3,9.3,10.3,11.95])
    f,ax=plt.subplots(figsize=(7.5,4.75));f.subplots_adjust(left=.095,right=.985,top=.90,bottom=.32)
    base=np.zeros(11)
    for key,label in zip(MAJOR,ML):
        vals=pct[key].to_numpy();ax.bar(pos,vals,bottom=base,width=.78,color=PAL[key],label=label,edgecolor='none');base+=vals
    ax.set_ylim(0,110);ax.set_xlim(-.55,12.5);ax.set_yticks([0,25,50,75,100]);ax.set_ylabel('QC-captured cells within sample (%)',fontsize=9)
    ax.set_xticks(pos,[f"{i[-4:]}\nn={n:,}" for i,n in zip(ids,wide.sum(axis=1))],fontsize=8);ax.tick_params(axis='x',length=0,pad=5);ax.tick_params(axis='y',labelsize=8)
    ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',color='#dddddd',lw=.55);ax.set_axisbelow(True)
    for x in [3.825,7.475,11.125]:ax.axvline(x,color='#a7adb1',ls='--',lw=.6)
    for a,b,l in [(0,3,'Adult normal'),(4,6,'iNOA'),(7,9,'KS'),(10,10,'AZFa')]:ax.text(np.mean(pos[a:b+1]),105,l,ha='center',va='center',fontsize=9,weight='bold')
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.24),ncol=5,fontsize=8,frameon=False,columnspacing=1.0,handlelength=1.2,handletextpad=.45)
    f.text(.5,.025,'GSM labels show accession suffixes; n is the sample\'s QC-captured cell count.',ha='center',fontsize=8)
    save(f,'S2_fig',out)
    pd.DataFrame({'major_compartment':MAJOR,'figure_label':ML,'Fig2B_RGB_hex':[PAL[k] for k in MAJOR]}).to_csv(out/'Compartment_Colour_Crosswalk.tsv',sep='\t',index=False)
    print('S2_COUNT_PARITY=110/110; PERCENT_PARITY=110/110')

def main():
    a=argparse.ArgumentParser();a.add_argument('archive',type=Path);a.add_argument('out',type=Path);args=a.parse_args();out=args.out
    assert D(args.archive.read_bytes())==H
    with zipfile.ZipFile(args.archive) as z:
        m=json.loads(z.read('Evidence_manifest.json'));assert len(m)==22 and z.testzip() is None
        for x in m: b=z.read(x['member']);assert D(b)==x['sha256'] and len(b)==x['bytes']
        out.mkdir(parents=True,exist_ok=False)
        def read(s):return pd.read_csv(io.BytesIO(z.read('new_aggregate/P148_B_'+s+'.tsv')),sep='\t')
        g=read('CellType_Specificity');c=read('Full_Reference_Compartment_Counts')
        assert len(g)==429 and len(c)==110 and c.cells.sum()==50685
        figure1(out);figure3(g,out);figureS2(c,z,out)
        (out/'Fig2.tif').write_bytes(z.read('R1_frozen_assets/Fig2.tif'))
        assert D((out/'Fig2.tif').read_bytes())=='d23c3e12071cba9b97c2c417314900c217b0bffdbf1ed6c09615370d8c78cb08'
        print('FIG2_PRESERVED_BYTE_FOR_BYTE=YES')
        print('FIGURES_CREATED=3; FIGURE_PRESERVED=1')
if __name__=='__main__':main()
