#!/usr/bin/env python3
"""XML / native-text geometry audit and librsvg raster previews.
Run: /usr/bin/python3 scripts/validate_sequencing_figures.py
Requires system PyGObject, librsvg, pycairo; does not modify SVGs.
Report includes conservative ink-box overlaps and selected synthetic-sequence
consistency checks and a vault-wide Markdown internal-link audit, not a general
scientific-correctness assessment. The generator itself is stdlib-only.
"""
from pathlib import Path
import xml.etree.ElementTree as E
import json, hashlib, re, math
from sequencing_markdown_links import audit_markdown_links
import gi, cairo
gi.require_version('Rsvg','2.0')
from gi.repository import Rsvg
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'01-测序技术与基因组变异/assets'
PREVIEW=Path('/tmp/sequencing-figure-review');PREVIEW.mkdir(exist_ok=True)
results=[]
for f in sorted(OUT.glob('0[1-7]-*.svg')):
 root=E.parse(f).getroot();w=float(root.get('width'));h=float(root.get('height'))
 handle=Rsvg.Handle.new_from_file(str(f))
 surface=cairo.ImageSurface(cairo.FORMAT_ARGB32,int(w),int(h));ctx=cairo.Context(surface)
 vp=Rsvg.Rectangle();vp.x=0;vp.y=0;vp.width=w;vp.height=h
 handle.render_document(ctx,vp);surface.write_to_png(str(PREVIEW/(f.stem+'.png')))
 boxes=[];outside=[];collisions=[];graphics_outside=[]
 definitions={e for defs in root.findall('{http://www.w3.org/2000/svg}defs') for e in defs.iter()}
 for e in root.iter():
  if e in definitions:continue  # Marker-local coordinates are not canvas coordinates.
  if e.tag.split('}')[-1] in ('path','rect','circle','ellipse','line'):
   assert e.get('id'), f'Unidentified graphic in {f.name}'
   ok,ink,logical=handle.get_geometry_for_layer('#'+e.get('id'),vp)
   assert ok, f'Graphic geometry unavailable: {f.name}#{e.get("id")}'
   if ink.width>0 and ink.height>0 and (ink.x < -.1 or ink.y < -.1 or ink.x+ink.width>w+.1 or ink.y+ink.height>h+.1):
    graphics_outside.append(e.get('id'))
 for e in root.findall('.//{http://www.w3.org/2000/svg}text'):
  assert e.get('id') and e.get('font-family'), f'Unidentified or unstyled native text in {f.name}'
  ok,ink,logical=handle.get_geometry_for_layer('#'+e.get('id'),vp)
  assert ok, f'Text geometry unavailable: {f.name}#{e.get("id")}'
  if ''.join(e.itertext()).strip():
   assert ink.width>0 and ink.height>0, f'Nonempty text has no measurable ink: {f.name}#{e.get("id")}'
  b=(ink.x,ink.y,ink.x+ink.width,ink.y+ink.height)
  t=''.join(e.itertext());boxes.append((t,b))
  if b[0]<0 or b[1]<0 or b[2]>w or b[3]>h:outside.append([t,list(b)])
 for i,(t,b) in enumerate(boxes):
  for u,c in boxes[i+1:]:
   dx=min(b[2],c[2])-max(b[0],c[0]);dy=min(b[3],c[3])-max(b[1],c[1])
   if dx>0.5 and dy>0.5:collisions.append([t,u,round(dx,1),round(dy,1)])
 assert len(root.findall('.//{http://www.w3.org/2000/svg}image'))==0, 'Raster image found'
 assert not any(e.tag.endswith('script') or e.get('href','').startswith(('http:', 'https:')) for e in root.iter()), 'External resource found'
 result=dict(file=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),width=w,height=h,xml_valid=True,native_text=True,embedded_raster=False,text_nodes=len(boxes),outside_canvas=outside,text_collisions=collisions,graphics_outside_canvas=graphics_outside)
 results.append(result)
 print(f.name,'XML: valid; outside:',len(outside),'collisions:',len(collisions),'graphics outside:',len(graphics_outside))
 for p in outside+collisions:print(' ',p)
(PREVIEW/'audit.json').write_text(json.dumps(results,ensure_ascii=False,indent=2))

assert len(results)==28, f'Expected 28 SVG files, found {len(results)}'
assert all(not r['outside_canvas'] and not r['text_collisions'] and not r['graphics_outside_canvas'] for r in results)
manifest=json.loads((OUT/'sequencing-figures-manifest.json').read_text())
assert {r['file'] for r in results}=={r['file'] for r in manifest['figures']}, 'Manifest file set differs'
for result in results:
 entry=next(m for m in manifest['figures'] if m['file']==result['file'])
 assert all(result[k]==entry[k] for k in ('sha256','width','height')), f'Stale manifest for {result["file"]}'
image_paths={}
for chapter,title in [('01','一代与二代测序原理'),('02','三代单分子长读长测序原理'),('03','从核酸样本到FASTQ'),('04','基因组变异全景与小变异检测'),('05','结构变异CNV与PAV'),('06','重复区变异STR与TE'),('07','变异后处理基准评估与功能注释')]:
 article=OUT.parent/f'{chapter}-{title}.md'
 links=re.findall(r'!\[[^\]]*\]\((assets/'+chapter+r'-[^)]+\.svg)\)',article.read_text())
 expected={r['file'] for r in results if r['file'].startswith(chapter+'-')}
 assert len(links)==4 and {Path(link).name for link in links}==expected, f'Chapter {chapter} image references do not match figures'
 link_checks=[dict(path=link,exists=(article.parent/link).is_file()) for link in links]
 assert all(link['exists'] for link in link_checks), f'Broken chapter {chapter} image path'
 image_paths[f'chapter{chapter}_image_paths']=link_checks

for source, expected_hash in manifest['source_sha256'].items():
 assert hashlib.sha256((OUT.parent/source).read_bytes()).hexdigest()==expected_hash, f'Stale source fingerprint: {source}'

# Check the delivered figure's quantitative metadata independently of its layout.
ab=E.parse(OUT/'04-mnv-phasing-and-ab.svg').getroot()
scientific_checks={}
for n in (10,30):
 tail=sum(math.comb(n,k)/2**n for k in range(n+1) if 5*k<=n or 5*k>=4*n)
 assert math.isclose(float(ab.get(f'data-ab{n}-tail')),tail,abs_tol=1e-13)
 scientific_checks[f'AB_{n}x_inclusive_tail_probability']=tail
balanced=math.comb(10,5)/2**10
assert math.isclose(float(ab.get('data-ab10-balanced')),balanced,abs_tol=1e-13)
scientific_checks['AB_10x_5_to_5_probability']=balanced
pileup=E.parse(OUT/'04-pileup-vs-local-assembly.svg').getroot()
ref=pileup.get('data-ref-sequence');alt=pileup.get('data-alt-sequence')
assert ref[:8]+ref[11:]==alt and ref[8:11]=='ACG' and len(ref)-len(alt)==3
scientific_checks['pileup_deletion_sequence_consistent']=True
# Independent rational expectations for the 50% abnormal-cell mixture.
cnv=E.parse(OUT/'05-cnv-log2-baf-loh.svg').getroot()
states=json.loads(cnv.get('data-mixture-states'))
expected=[('AB',2,0,.5,.5),('A',1.5,math.log2(.75),1/3,2/3),
          ('AA',2,0,.25,.75),('AAB',2.5,math.log2(1.25),.4,.6),
          ('AAA',2.5,math.log2(1.25),.2,.8)]
assert len(states)==len(expected)
for actual,(label,*numbers) in zip(states,expected):
 assert actual['state']==label
 for key,value in zip(('cn_obs','log2','baf_low','baf_high'),numbers):
  assert math.isclose(actual[key],value,abs_tol=1e-12), (label,key)
scientific_checks['CNV_50_percent_mixture_five_states']=states
bnd=E.parse(OUT/'05-bnd-breakend-brackets.svg').getroot()
bnd_text=[e.text or '' for e in bnd.findall('.//{http://www.w3.org/2000/svg}text')]
for form in ('t[p[','t]p]',']p]t','[p[t'):
 assert any(t.startswith(form+'  ·') for t in bnd_text), form
assert any('ALT=A[chr2:200[' in t for t in bnd_text)
assert any('ALT=]chr1:100]T' in t for t in bnd_text)
scientific_checks['BND_four_forms_and_reciprocal_mate_example']=True

# Chapter 06: independently derive motif counts and net insertion lengths.
str_root=E.parse(OUT/'06-str-interruptions-and-catalog.svg').getroot()
alleles=json.loads(str_root.get('data-alleles'))
expected_sequences=['CAG'*6, 'CAG'*3+'CAA'+'CAG'*2, 'CAG'*3+'CCG'*3,
                    'CAG'*3+'CA', 'A'+'CAG'*6]
expected_stats=[(18,6,6,0),(18,5,3,0),(18,3,3,0),(11,3,3,0),(18,6,6,1)]
assert len(alleles)==5
for actual, seq, expected in zip(alleles,expected_sequences,expected_stats):
 assert actual['sequence']==seq
 assert tuple(actual[k] for k in ('array_bp','cag','longest','padding'))==expected
 array=seq[actual['padding']:]
 tokens=[array[i:i+3] for i in range(0,len(array),3)]
 run=longest=count=0
 for token in tokens:
  count+=token=='CAG'
  run=run+1 if token=='CAG' else 0
  longest=max(longest,run)
 assert len(array)==actual['array_bp'] and count==actual['cag'] and longest==actual['longest']
 assert ''.join(actual['units'])==array
assert json.loads(str_root.get('data-catalog-lengths'))==[109-100,118-100]
scientific_checks['STR_five_sequence_lengths_counts_longest_runs_and_padding']=True
scientific_checks['STR_catalog_half_open_lengths_bp']=[9,18]
str_reads=E.parse(OUT/'06-str-short-vs-long-reads.svg').getroot()
haplotypes=json.loads(str_reads.get('data-haplotypes'))
assert haplotypes==[dict(al=300,cag=100,caa=0),dict(al=330,cag=109,caa=1)]
for hap in haplotypes:
 assert hap['al']==3*(hap['cag']+hap['caa'])
scientific_checks['TRGT_synthetic_haplotype_lengths_and_CAG_counts']=haplotypes
te=E.parse(OUT/'06-te-insertion-signatures.svg').getroot()
lengths=json.loads(te.get('data-te-lengths'))
assert lengths==dict(body=300,tsd=5,net_without_poly_a=305)
assert lengths['body']+2*lengths['tsd']-lengths['tsd']==lengths['net_without_poly_a']
scientific_checks['TE_net_insertion_excluding_poly_A_bp']=305
workflow=E.parse(OUT/'06-repeat-variant-workflow-map.svg').getroot()
workflow_text=' '.join(workflow.itertext())
for term in ('ExpansionHunter','TRGT','ngs_te_mapper2','McClintock','xTea','Sniffles2',
             'RepeatMasker','BLAST','unknown / NA','禁止把未做序列分解与去重'):
 assert term in workflow_text, f'Missing workflow branch / safeguard: {term}'
scientific_checks['repeat_workflow_tool_branches_and_unknown_state']=True

# Chapter 07: recompute sequence equivalence, boolean logic, interval scope,
# transcript lengths, strand, translation and annotation multiplicity.
norm=E.parse(OUT/'07-vcf-norm-and-bcftools-logic.svg').getroot()
model=json.loads(norm.get('data-normalization'))
def replace_allele(ref, pos, before, after):
 assert ref[pos-1:pos-1+len(before)]==before
 return ref[:pos-1]+after+ref[pos-1+len(before):]
for pos,ref,alt in model['representations']:
 assert replace_allele(model['reference'],pos,ref,alt)==model['alternate']=='GAAAC'
trim=model['trim']
assert replace_allele(trim['ref'],*trim['normalized'])==trim['alt']=='TGC'
split=model['split']
assert split['alts']==['G','CA'] and split['gt']==[1,2]
assert split['split_gt']==[[int(a==i) for a in split['gt']] for i in (1,2)]
samples=model['samples']
within=any(x['DP']>=8 and x['GQ']>=20 for x in samples)
across=any(x['DP']>=8 for x in samples) and any(x['GQ']>=20 for x in samples)
assert not within and across
norm_text=' '.join(norm.itertext())
for term in ('FMT/DP>=8 & FMT/GQ>=20','FMT/DP>=8 && FMT/GQ>=20',
             'filter -S .','+fill-tags','AC / AN / AF','./. ≠ 0/0'):
 assert term in norm_text, term
scientific_checks['VCF_normalized_haplotype_split_GT_and_sample_logic']=True

bench=E.parse(OUT/'07-benchmark-callable-regions.svg').getroot()
model=json.loads(bench.get('data-benchmark'))
truth=set(model['truth']);calls=set(model['calls'])
tp,fp,fn=len(truth&calls),len(calls-truth),len(truth-calls)
assert (tp,fp,fn)==(2,1,1)
precision=tp/(tp+fp);recall=tp/(tp+fn);f1=2*tp/(2*tp+fp+fn)
assert precision==recall==f1==2/3
points=lambda intervals:{i for start,end in intervals for i in range(start,end)}
target,callable_region,confident=(points(model[k]) for k in ('target','callable','confident'))
assert points(model['evaluation'])==target&confident
assert points(model['conditional_evaluation'])==target&confident&callable_region
assert model['unknown_candidate'] in (target&callable_region)-confident
scientific_checks['benchmark_TP_FP_FN']={'TP':tp,'FP':fp,'FN':fn,'precision':precision,'recall':recall,'F1':f1}
scientific_checks['benchmark_unknown_outside_confident_and_declared_denominator']=True

gene=E.parse(OUT/'07-gff3-strand-cds-phase.svg').getroot()
model=json.loads(gene.get('data-gene-model'))
length=lambda exon:exon[1]-exon[0]+1
assert length(model['gene'])==410
assert [sum(map(length,model[k])) for k in ('tx1','tx2')]==[180,140]
all_exons=model['tx1']+model['tx2']
assert sum(map(length,all_exons))==320
assert len({p for a,b in all_exons for p in range(a,b+1)})==200
assert (101-1,160)==(100,160) and 160-100==length(model['tx1'][0])
revcomp=lambda seq:seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
transcript=''.join(revcomp(e[2]) for e in sorted(model['negative_exons'],reverse=True))
assert transcript==model['negative_transcript']=='GTAAGACT'
total=0
for start,end,seq,phase in model['cds']:
 assert len(seq)==end-start+1 and phase==(3-total%3)%3
 total+=len(seq)
cds=''.join(e[2] for e in model['cds'])
codons=[cds[i:i+3] for i in range(0,len(cds),3)]
assert codons==model['codons']==['ATG','AAA','TTT','TAA']
scientific_checks['GFF_lengths_union_negative_strand_and_CDS_phase']=True

annotation=E.parse(OUT/'07-multi-alt-annotation-and-triage.svg').getroot()
model=json.loads(annotation.get('data-annotation'))
relations=model['relations']
assert {(r['alt'],r['transcript']) for r in relations}=={(a,t) for a in ('T','A') for t in ('tx1','tx2')}
assert len(relations)==4 and [r['impact'] for r in relations]==['HIGH','MODIFIER','MODERATE','MODIFIER']
code={'CAA':'Gln','TAA':'Stop','AAA':'Lys','TCT':'Ser','ACT':'Thr','TGT':'Cys','AGT':'Ser'}
for r in relations:
 if r['transcript']=='tx1':
  assert r['codon']==r['alt']+model['reference_codon'][1:]
  assert (r['consequence']=='stop_gained')==(code[r['codon']]=='Stop')
 else:
  assert r['codon'] is None and r['consequence']=='intron_variant'
ref,first,second,combined=model['haplotype_codons']
assert (first,second,combined)==('A'+ref[1:],ref[0]+'G'+ref[2:],first[0]+second[1]+ref[2:])
assert code[ref]==code[combined]=='Ser' and code[first]=='Thr' and code[second]=='Cys'
scientific_checks['ALT_transcript_four_relations_and_cis_synonymous_codon']=True

markdown_links=audit_markdown_links(ROOT)
(OUT/'markdown-links-validation.json').write_text(json.dumps(markdown_links,ensure_ascii=False,indent=2)+'\n')
assert not markdown_links['broken_links'], f"Broken Markdown links: {markdown_links['broken_links']}"
summary=dict(svg_count=len(results),xml_valid_count=len(results),
             text_collision_count=sum(len(r['text_collisions']) for r in results),
             text_outside_canvas_count=sum(len(r['outside_canvas']) for r in results),
             graphics_outside_canvas_count=sum(len(r['graphics_outside_canvas']) for r in results),
             valid_article_image_paths=sum(len(v) for v in image_paths.values()),
             markdown_files=markdown_links['markdown_files'],
             valid_markdown_internal_links=markdown_links['internal_link_count'],
             broken_markdown_internal_links=len(markdown_links['broken_links']))
print(f"PASS: {len(results)} XML files; 0 text collisions; 0 text / graphics outside canvas; all 28 article image paths valid (4 in chapter 07).")
print(f"Markdown: {summary['markdown_files']} files; {summary['valid_markdown_internal_links']} internal links; 0 broken links.")
(OUT/'sequencing-figures-validation.json').write_text(json.dumps({'renderer':'librsvg 2 / Pango; Source Han Sans CN installed','summary':summary,'checks':results,**image_paths,'scientific_checks':scientific_checks},ensure_ascii=False,indent=2)+'\n')
