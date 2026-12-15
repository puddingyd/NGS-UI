// IGV CNV/SV coverage view (v10.124, v10.126): synthetic data only.
// Needs Playwright (NODE_PATH), python3 with pysam + pyBigWig, and a local
// igv.js build because the CDN is not reachable from test hosts:
//   npm pack igv@2 && tar xzf igv-*.tgz   →  IGV_JS=package/dist/igv.min.js
// Checks that a large WGS CNV opens with coverage tracks only (no BAM read
// requests), that the breakpoint button loads reads, that WES still loads
// reads only when 顯示 reads is ticked (v10.136), with copy ratio + mosdepth
// depth (shared y-axis across samples) and no BAF by default; v10.137: depth
// tracks first, then copy ratio, WES lists all three samples' BAMs and the
// ticked reads show coverage only on one fixed scale, that NCKUH
// text coverage is drawn from /cnv-data, that the SNV-VCF BAF gives two
// tracks on WGS, and that comparison samples keep the ranked order with sex.
const {chromium}=require('playwright');
const fs=require('node:fs'),os=require('node:os'),path=require('node:path'),http=require('node:http'),
  assert=require('node:assert/strict'),{execFileSync}=require('node:child_process');
const repo=path.resolve(__dirname,'..');
const igvJs=process.env.IGV_JS;
if(!igvJs||!fs.existsSync(igvJs)){console.log('SKIP: set IGV_JS to a local igv.min.js');process.exit(0);}
const dir=fs.mkdtempSync(path.join(os.tmpdir(),'igvcov-'));
const gen=`
import sys, pysam, pyBigWig, random
d = sys.argv[1]
L = 6_000_000
with open(f"{d}/ref.fa", "w") as fh:
    fh.write(">chr1\\n")
    seq = ("ACGTTGCA" * (L // 8))
    for i in range(0, L, 60): fh.write(seq[i:i+60] + "\\n")
pysam.faidx(f"{d}/ref.fa")
hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}
for sid in ("S1", "S2"):
    out = pysam.AlignmentFile(f"{d}/{sid}.unsorted.bam", "wb", header=hdr)
    random.seed(1)
    # Reads across the whole event so any read loading shows up as large ranges.
    for i, pos in enumerate(sorted(random.randrange(0, L - 200) for _ in range(60000))):
        a = pysam.AlignedSegment(); a.query_name = f"r{i}"; a.flag = 0
        a.reference_id = 0; a.reference_start = pos; a.mapping_quality = 60
        a.cigarstring = "100M"; a.query_sequence = "".join(random.choice("ACGT") for _ in range(100))
        a.query_qualities = pysam.qualitystring_to_array("I" * 100); out.write(a)
    out.close()
    pysam.sort("-o", f"{d}/{sid}.bam", f"{d}/{sid}.unsorted.bam"); pysam.index(f"{d}/{sid}.bam")
for name, vals in (("tn", None), ("seg", "seg"), ("baf", "baf")):
    bw = pyBigWig.open(f"{d}/S1.{name}.bw", "w"); bw.addHeader([("chr1", L)])
    starts = list(range(0, L, 5000)); ends = [s + 5000 for s in starts]
    if vals == "seg": v = [-1.0 if 1_000_000 <= s < 4_000_000 else 0.0 for s in starts]
    elif vals == "baf": v = [0.5 if (s // 5000) % 2 else 0.0 for s in starts]
    else: v = [(-1.0 if 1_000_000 <= s < 4_000_000 else 0.0) + ((s // 5000) % 5 - 2) * 0.05 for s in starts]
    bw.addEntries(["chr1"] * len(starts), starts, ends=ends, values=v); bw.close()
`;
execFileSync('python3',['-c',gen,dir]);
const igvSource=fs.readFileSync(igvJs);
let requests=[];let ranges=[];
let covTracks={};
let cnvDataCalls=[];let bafCalls=[];let bamsQuery='';
const server=http.createServer((req,res)=>{
  const u=new URL(req.url,'http://localhost');const p=u.pathname;
  const json=(v)=>{res.writeHead(200,{'Content-Type':'application/json'});res.end(JSON.stringify(v));};
  if(p==='/api/auth/me')return json({id:1,username:'boss',name:'B',role:'admin'});
  if(p==='/api/igv/bams'){
    bamsQuery=u.search;
    const s2={label:'S2 (run)',sample_id:'S2',batch:'run',path:`${dir}/S2.bam`,index_path:`${dir}/S2.bam.bai`,source:'dragen',sex:'XY'};
    const s3={label:'S3 (run)',sample_id:'S3',batch:'run',path:`${dir}/S3.bam`,index_path:`${dir}/S3.bam.bai`,source:'dragen',sex:'XX'};
    return json({primary:{label:'S1 (run)',sample_id:'S1',batch:'run',path:`${dir}/S1.bam`,index_path:`${dir}/S1.bam.bai`,source:'dragen'},
      primary_sex:'XY',siblings:[s2],batch_samples:[s2,s3],resolved_sample_id:'S1',roots:[]});
  }
  if(p==='/api/igv/baf-data'){
    bafCalls.push(u.searchParams.get('path'));
    const starts=[],values=[],hs=[],he=[],hv=[];
    for(let s=0;s<6_000_000;s+=2000){starts.push(s);values.push(s>=1_000_000&&s<4_000_000?1:((s/2000)%2?0.52:1));}
    for(let s=0;s<6_000_000;s+=100000){hs.push(s);he.push(s+100000);hv.push(s>=1_000_000&&s<4_000_000?0:0.5);}
    return json({kind:'vcf_baf',chr:'chr1',sites:starts.length,points:{starts,values},het:{starts:hs,ends:he,values:hv,run:50}});
  }
  if(p==='/api/igv/batch-samples')return json({samples:[]});
  if(p==='/api/igv/genome')return json({ok:true,config:{id:'hg38',name:'test',
    fastaURL:`/api/igv/file?path=${encodeURIComponent(dir+'/ref.fa')}`,indexURL:`/api/igv/file?path=${encodeURIComponent(dir+'/ref.fa.fai')}`}});
  if(p==='/api/igv/cnv-tracks'){
    return json({samples:u.searchParams.getAll('bam').map(b=>({bam:b,tracks:covTracks[path.basename(b)]||[]}))});
  }
  if(p==='/api/igv/cnv-data'){
    cnvDataCalls.push(u.searchParams.get('path'));
    const starts=[],ends=[],values=[];
    const depthScale=/S2\.regions/.test(u.searchParams.get('path'))?2:/regions/.test(u.searchParams.get('path'))?1:0;
    for(let s=0;s<6_000_000;s+=20000){starts.push(s);ends.push(s+20000);
      values.push(depthScale?depthScale*(s>=1_000_000&&s<4_000_000?40:80):(s>=1_000_000&&s<4_000_000?-1:0));}
    return json({kind:'gatk_cr',chr:'chr1',starts,ends,values,downsampled:false});
  }
  if(p==='/api/igv/file'){
    const f=u.searchParams.get('path');requests.push(f);ranges.push([f,req.headers.range||'']);
    const buf=fs.readFileSync(f);const m=/bytes=(\d+)-(\d*)/.exec(req.headers.range||'');
    if(!m){res.writeHead(200,{'Content-Length':buf.length});return res.end(buf);}
    const s=+m[1],e=Math.min(m[2]?+m[2]:buf.length-1,buf.length-1);
    res.writeHead(206,{'Content-Range':`bytes ${s}-${e}/${buf.length}`,'Content-Length':e-s+1,'Accept-Ranges':'bytes'});
    return res.end(buf.subarray(s,e+1));
  }
  if(p.startsWith('/api/')){
    let value={};
    if(p==='/api/options')value={category_options:[],category_counts:{},category_revision:'r'};
    else if(p==='/api/samples/unregistered')value={items:[],updated_at:1};
    else if(p==='/api/samples'||p==='/api/dragen/jobs')value=[];
    else if(p==='/api/secondary/launches/active')value={items:[]};
    return json(value);
  }
  const target=path.resolve(repo,'frontend',p==='/'?'index.html':p.slice(1));
  if(!target.startsWith(path.join(repo,'frontend')+path.sep)||!fs.existsSync(target)){res.writeHead(404);res.end();return;}
  res.setHeader('Content-Type',target.endsWith('.js')?'text/javascript':target.endsWith('.css')?'text/css':'text/html; charset=utf-8');
  let body=fs.readFileSync(target,'utf8');
  if(p==='/app.js')body+=`
window.igvTest={setData(d){state.data=d;},open:openIgvModal,browser:()=>_igvBrowser};`;
  res.end(body);
});
// Bytes of BAM data beyond the header block (igv.js always reads the header).
const bamBytes=()=>ranges.filter(r=>r[0].endsWith('.bam')).reduce((n,[,r])=>{
  const m=/bytes=(\d+)-(\d+)/.exec(r);return n+(m?Math.max(0,+m[2]-Math.max(+m[1],65536)+1):0);},0);
async function open(page,test,variant){
  requests=[];ranges=[];cnvDataCalls=[];bafCalls=[];
  await page.evaluate(([test,variant])=>{
    igvTest.setData({sample_id:'S1',genome_build:'hg38',meta:{Test:test,LIS_ID:'S1'}});
    igvTest.open(variant);
  },[test,variant]);
  await page.waitForFunction(()=>!document.getElementById('igv-load-btn').disabled);
}
async function load(page){
  await page.click('#igv-load-btn');
  await page.waitForFunction(()=>/已載入/.test(document.getElementById('igv-load-status').textContent),null,{timeout:30000});
  await page.waitForTimeout(1500);
}
(async()=>{
  await new Promise(r=>server.listen(0,r));
  const base=`http://127.0.0.1:${server.address().port}/`;
  const browser=await chromium.launch();
  const page=await browser.newPage({viewport:{width:1400,height:1000}});
  const errors=[];page.on('pageerror',e=>errors.push(String(e)));
  await page.route('https://cdn.jsdelivr.net/npm/igv@2/dist/igv.min.js',r=>r.fulfill({body:igvSource,contentType:'text/javascript'}));
  try{
    await page.goto(base);
    await page.waitForFunction(()=>window.igvTest);
    const cnv={source:'cnv',sv_type:'DEL',CHROM:'chr1',POS:1000001,END:4000000,id:'CNV1'};
    // WGS DRAGEN: own BAM only, coverage for primary + sibling (sibling has none).
    covTracks={'S1.bam':[
      {kind:'dragen_tn',role:'signal',label:'tn',format:'bigwig',path:`${dir}/S1.tn.bw`},
      {kind:'dragen_seg',role:'segment',label:'seg',format:'data',path:`${dir}/S1.seg.called`},
      {kind:'vcf_baf',role:'baf',label:'BAF',format:'baf',path:`${dir}/S1.hard-filtered.vcf.gz`}]};
    await open(page,'WGS',cnv);
    await page.waitForFunction(()=>document.querySelectorAll('#igv-cov-list li').length===1);
    assert.equal(await page.$$eval('#igv-bam-list li',l=>l.length),1,'only the sample BAM by default');
    assert.match(bamsQuery,/chrom=chr1/,'event chromosome sent for sibling ranking');
    assert.deepEqual(await page.$$eval('#igv-bam-add-select option',o=>o.slice(1).map(x=>x.textContent)),
      ['S2 (run) · 男','S3 (run) · 女'],'ranked siblings with sex in the dropdown');
    assert.match(await page.textContent('#igv-bam-list'),/S1 \(run\) · 男/);
    assert.match(await page.textContent('#igv-cov-hint'),/200 kb/);
    await load(page);
    assert.equal(await page.evaluate(()=>[].concat(igvTest.browser().currentLoci())[0].replace(/,/g,"")),'chr1:1-5500000');
    assert.ok(requests.some(f=>f.endsWith('S1.tn.bw')),'bigWig read');
    assert.equal(bamBytes(),0,'no BAM read data at the whole-event view');
    const names=await page.evaluate(()=>igvTest.browser().trackViews.map(v=>v.track.name));
    assert.ok(names.includes('S1 copy ratio (log2)'));
    assert.ok(names.includes('S1 · BAF（對折）'));
    assert.ok(names.includes('S1 · 異合子比例'));
    assert.deepEqual(bafCalls,[`${dir}/S1.hard-filtered.vcf.gz`]);
    if(process.env.SHOTS)await page.screenshot({path:`${process.env.SHOTS}/igv-wgs-cnv.png`});
    await page.click('#igv-bp-buttons button[data-bp="left"]');
    await page.waitForTimeout(2500);
    assert.equal(await page.evaluate(()=>[].concat(igvTest.browser().currentLoci())[0].replace(/,/g,"")),'chr1:997501-1002501');
    assert.ok(bamBytes()>0,'reads load at the breakpoint');
    if(process.env.SHOTS)await page.screenshot({path:`${process.env.SHOTS}/igv-wgs-bp.png`});
    // Reload replaces the browser instead of stacking a second one.
    await page.click('#igv-load-btn');
    await page.waitForTimeout(2500);
    assert.equal(await page.$$eval('#igv-host .igv-container, #igv-host > div',l=>l.length),1);
    await page.click('[data-close="igv-modal"]');

    // WES NCKUH: copy ratio + mosdepth depth by default, no BAF, no reads
    // until 顯示 reads is ticked; depth tracks share one y-axis.
    const wesTracks=(id)=>[{kind:'gatk_cr',role:'signal',label:'GATK',format:'data',path:`${dir}/${id}.denoisedCR.tsv`},
      {kind:'vcf_baf',role:'baf',label:'BAF',format:'baf',path:`${dir}/${id}.ensemble.fixed.vcf.gz`},
      {kind:'mosdepth',role:'depth',label:'depth',format:'data',path:`${dir}/${id}.regions.bed.gz`}];
    covTracks={'S1.bam':wesTracks('S1'),'S2.bam':wesTracks('S2')};
    await open(page,'WES',{...cnv,END:1005000});
    await page.waitForFunction(()=>document.querySelectorAll('#igv-cov-list li').length===2);
    assert.equal(await page.$$eval('#igv-bam-list li',l=>l.length),2,'WES lists the sibling BAMs too');
    assert.equal(await page.isVisible('#igv-cov-depth-label'),true);
    assert.equal(await page.isChecked('#igv-cov-depth'),true,'mosdepth on by default for WES');
    assert.equal(await page.isChecked('#igv-cov-reads'),false,'reads off by default for WES');
    assert.doesNotMatch(await page.textContent('#igv-cov-list'),/BAF/);
    assert.match(await page.textContent('#igv-cov-hint'),/顯示 reads/);
    await load(page);
    assert.deepEqual([...cnvDataCalls].sort(),[`${dir}/S1.denoisedCR.tsv`,`${dir}/S1.regions.bed.gz`,
      `${dir}/S2.denoisedCR.tsv`,`${dir}/S2.regions.bed.gz`].sort());
    assert.deepEqual(bafCalls,[],'no BAF for WES');
    assert.equal(bamBytes(),0,'no reads until asked');
    const wesNames=await page.evaluate(()=>igvTest.browser().trackViews.map(v=>v.track.name));
    assert.ok(!wesNames.some(n=>/BAF|異合子/.test(n)));
    assert.ok(!wesNames.some(n=>/S1 \(run\)/.test(n)),'no alignment track');
    const firstRatio=wesNames.findIndex(n=>/copy ratio/.test(n));
    const lastDepth=wesNames.map(n=>/ · depth$/.test(n)).lastIndexOf(true);
    assert.ok(lastDepth>=0&&firstRatio>lastDepth,`depth tracks first, then copy ratio: ${wesNames}`);
    const depthMax=await page.evaluate(()=>igvTest.browser().trackViews
      .filter(v=>/ · depth$/.test(v.track.name)).map(v=>v.track.dataRange.max));
    assert.equal(depthMax.length,2);
    assert.equal(depthMax[0],depthMax[1],'mosdepth tracks share one y-axis');
    assert.ok(depthMax[0]>=160,'scaled to the deeper sample');
    if(process.env.SHOTS)await page.screenshot({path:`${process.env.SHOTS}/igv-wes-cnv.png`});
    await page.check('#igv-cov-reads');
    await page.waitForTimeout(2500);
    assert.ok(bamBytes()>0,'WES reads load once ticked');
    const readTracks=await page.evaluate(()=>igvTest.browser().trackViews
      .filter(v=>v.track.type==='alignment')
      .map(v=>({name:v.track.name,show:v.track.showAlignments,h:v.track.height,
        max:v.track.coverageTrack?.dataRange?.max,auto:v.track.coverageTrack?.autoscale})));
    assert.equal(readTracks.length,2,'reads for both samples');
    assert.ok(readTracks.every(t=>t.show===false&&t.h===50&&t.auto===false),JSON.stringify(readTracks));
    assert.equal(readTracks[0].max,readTracks[1].max,'one coverage scale for every sample');
    assert.equal(readTracks[0].max,250,'scaled from mosdepth in view (160 × 1.5 → 250)');
    const allNames=await page.evaluate(()=>igvTest.browser().trackViews.map(v=>v.track.name));
    const firstRead=allNames.findIndex(n=>/\(run\)/.test(n));
    assert.ok(firstRead>allNames.findLastIndex(n=>/copy ratio| · depth$/.test(n)),`reads at the bottom: ${allNames}`);
    if(process.env.SHOTS)await page.screenshot({path:`${process.env.SHOTS}/igv-wes-cnv-reads.png`});
    await page.click('[data-close="igv-modal"]');

    // WES large CNV: coverage only at the whole-event view (no shared
    // autoscale group pulling every read in).
    await open(page,'WES',cnv);
    await page.check('#igv-cov-reads');
    await load(page);
    assert.equal(await page.evaluate(()=>[].concat(igvTest.browser().currentLoci())[0].replace(/,/g,"")),'chr1:1-5500000');
    assert.equal(bamBytes(),0,'no BAM read data for a large WES CNV');
    assert.match(await page.textContent('#igv-cov-hint'),/5 Mb/);
    await page.click('[data-close="igv-modal"]');

    // SNV view unchanged: no coverage section, siblings loaded as BAMs.
    await open(page,'WGS',{CHROM:'chr1',POS:1000000,REF:'A',ALT:'G',id:'chr1-1000000-A-G'});
    assert.equal(await page.isVisible('#igv-cov-section'),false);
    assert.equal(await page.isVisible('#igv-bp-buttons'),false);
    assert.equal(await page.$$eval('#igv-bam-list li',l=>l.length),2);
    await load(page);
    await page.waitForTimeout(2500);
    // SNV reads must show (an `undefined` showAlignments in the config hid them).
    const snvTracks=await page.evaluate(()=>igvTest.browser().trackViews
      .filter(v=>v.track.type==='alignment')
      .map(v=>({show:v.track.showAlignments,cov:v.track.coverageTrackHeight,h:v.track.height})));
    assert.equal(snvTracks.length,2);
    assert.ok(snvTracks.every(t=>t.show===true&&t.cov===50&&t.h===300),JSON.stringify(snvTracks));
    if(process.env.SHOTS)await page.screenshot({path:`${process.env.SHOTS}/igv-snv.png`});
    assert.deepEqual(errors,[]);
    console.log('browser_igv_coverage: ok');
  }finally{await browser.close();server.close();fs.rmSync(dir,{recursive:true,force:true});}
})().catch(e=>{console.error(e);process.exit(1);});
