/* AlignScope browser demonstration. No external libraries or network calls. */
(() => {
  "use strict";
  const $ = id => document.getElementById(id);
  const alphabet = {
    A:"A", C:"C", G:"G", T:"T", R:"AG", Y:"CT", S:"GC", W:"AT", K:"GT", M:"AC",
    B:"CGT", D:"AGT", H:"ACT", V:"ACG", N:"ACGT"
  };
  let lastReport = null;
  let caseLibrary = null;
  let selectedCase = null;
  let lastLibraryResults = null;

  function parseSequence(raw, name) {
    const lines = raw.trim().split(/\r?\n/).map(x => x.trim()).filter(Boolean);
    if (!lines.length) throw Error(`${name} 不能为空。`);
    const headers = lines.filter(x => x.startsWith(">"));
    if (headers.length > 1 || (headers.length === 1 && !lines[0].startsWith(">"))) throw Error(`${name} 只能包含一条 FASTA 记录。`);
    const sequence = lines.filter(x => !x.startsWith(">" )).join("").replace(/\s/g, "").toUpperCase();
    if (!sequence) throw Error(`${name} 没有碱基。`);
    if (sequence.length > 240) throw Error(`${name} 超过网页演示上限 240 nt。`);
    for (let i=0; i<sequence.length; i++) if (!alphabet[sequence[i]]) throw Error(`${name} 第 ${i+1} 位的 “${sequence[i]}” 不是支持的 DNA/IUPAC 字符。`);
    return sequence;
  }

  function readConfig() {
    for (const id of ["match", "mismatch", "gap-open", "gap-extend"]) {
      if ($(id).value.trim() === "") throw Error("打分参数不能为空。");
    }
    const config = { mode:$("mode").value, match:Number($("match").value), mismatch:Number($("mismatch").value), open:Number($("gap-open").value), extend:Number($("gap-extend").value) };
    if (Object.values(config).some(x => typeof x === "number" && !Number.isFinite(x))) throw Error("所有打分参数都必须是有限数字。");
    if (config.match < 0 || config.mismatch > 0 || config.open > 0 || config.extend > 0) throw Error("匹配得分须非负；错配和缺口得分须非正。");
    return config;
  }

  function substitution(a,b,cfg) {
    const x=alphabet[a], y=alphabet[b];
    let overlap=0;
    for (const letter of x) if (y.includes(letter)) overlap++;
    const p=overlap/(x.length*y.length);
    return p*cfg.match+(1-p)*cfg.mismatch;
  }

  // Three-state Gotoh DP. States: 0=paired, 1=gap in B, 2=gap in A.
  function align(a,b,cfg) {
    const m=a.length,n=b.length,cols=n+1,size=(m+1)*cols,local=cfg.mode==="local",negative=-1e100;
    const scores=[new Float64Array(size),new Float64Array(size),new Float64Array(size)];
    const parents=[new Int8Array(size),new Int8Array(size),new Int8Array(size)];
    for(let k=0;k<3;k++){scores[k].fill(local?0:negative);parents[k].fill(-1)}
    scores[0][0]=0;
    let best=0,bestIndex=0,bestState=0,hasTie=false;
    for(let i=0;i<=m;i++){
      for(let j=0;j<=n;j++){
        if(i===0&&j===0)continue;
        const p=i*cols+j;
        if(!local && i===0){const left=p-1; if(j===1){scores[2][p]=scores[0][left]+cfg.open;parents[2][p]=0}else{scores[2][p]=scores[2][left]+cfg.extend;parents[2][p]=2}continue}
        if(!local && j===0){const up=p-cols; if(i===1){scores[1][p]=scores[0][up]+cfg.open;parents[1][p]=0}else{scores[1][p]=scores[1][up]+cfg.extend;parents[1][p]=1}continue}
        if(i===0||j===0)continue;
        const diagonal=p-cols-1,up=p-cols,left=p-1;
        let from=0,top=scores[0][diagonal];
        for(let k=1;k<3;k++)if(scores[k][diagonal]>top+1e-9){top=scores[k][diagonal];from=k}
        if(local&&top+substitution(a[i-1],b[j-1],cfg)<=0){scores[0][p]=0;parents[0][p]=-1}
        else {scores[0][p]=top+substitution(a[i-1],b[j-1],cfg);parents[0][p]=from}
        const startI=scores[0][up]+cfg.open,extendI=scores[1][up]+cfg.extend;
        if(local&&Math.max(startI,extendI)<=0){scores[1][p]=0;parents[1][p]=-1}
        else if(startI>=extendI-1e-9){scores[1][p]=startI;parents[1][p]=0}
        else{scores[1][p]=extendI;parents[1][p]=1}
        const startD=scores[0][left]+cfg.open,extendD=scores[2][left]+cfg.extend;
        if(local&&Math.max(startD,extendD)<=0){scores[2][p]=0;parents[2][p]=-1}
        else if(startD>=extendD-1e-9){scores[2][p]=startD;parents[2][p]=0}
        else{scores[2][p]=extendD;parents[2][p]=2}
        if(local)for(let k=0;k<3;k++)if(scores[k][p]>best+1e-9){best=scores[k][p];bestIndex=p;bestState=k}
      }
    }
    if(!local){bestIndex=m*cols+n;best=scores[0][bestIndex];bestState=0;for(let k=1;k<3;k++)if(scores[k][bestIndex]>best+1e-9){best=scores[k][bestIndex];bestState=k}}
    if(local&&best<=0)return{score:0,pairs:[],columns:[],startA:0,endA:0,startB:0,endB:0,hasTie:false};
    let i=Math.floor(bestIndex/cols),j=bestIndex%cols,state=bestState;
    const endA=i,endB=j,columns=[],pairs=[];
    while((local?scores[state][i*cols+j]>1e-9:i>0||j>0)){
      const p=i*cols+j,parent=parents[state][p];
      if(parent<0)break;
      if(state===0){
        if(i===0||j===0)break;
        const diag=p-cols-1,v=[scores[0][diag],scores[1][diag],scores[2][diag]];
        if(v.filter(x=>Math.abs(x-v[parent])<1e-9).length>1)hasTie=true;
        columns.push({a:a[i-1],b:b[j-1],i:i-1,j:j-1});pairs.push([i-1,j-1]);i--;j--;
      }else if(state===1){
        if(i===0)break;
        if(Math.abs(scores[0][p-cols]+cfg.open-(scores[1][p-cols]+cfg.extend))<1e-9)hasTie=true;
        columns.push({a:a[i-1],b:"-",i:i-1,j:null});i--;
      }else{
        if(j===0)break;
        if(Math.abs(scores[0][p-1]+cfg.open-(scores[2][p-1]+cfg.extend))<1e-9)hasTie=true;
        columns.push({a:"-",b:b[j-1],i:null,j:j-1});j--;
      }
      state=parent;
    }
    columns.reverse();pairs.reverse();
    return{score:best,pairs,columns,startA:i,endA,startB:j,endB,hasTie};
  }

  function scanConfigs(cfg,radius=1){
    if(!Number.isInteger(radius)||radius<1||radius>2)throw Error("扫描半径只能是 1 或 2。");
    const combos=[],seen=new Set();
    for(let deltaM=-radius;deltaM<=radius;deltaM++)for(let deltaO=-radius;deltaO<=radius;deltaO++){
      const mismatch=cfg.mismatch+deltaM,open=cfg.open+deltaO;
      if(mismatch>0||open>0)continue;
      const key=`${mismatch}|${open}`;if(seen.has(key))continue;seen.add(key);
      combos.push({...cfg,mismatch,open});
    }
    return combos;
  }

  function analyze(a,b,cfg,options={}){
    const radius=options.radius??1,reference=align(a,b,cfg),configs=scanConfigs(cfg,radius),count=new Map(),scanResults=[];
    const referenceKeys=new Set(reference.pairs.map(([i,j])=>`${i},${j}`));
    for(const config of configs){
      const result=align(a,b,config),keys=new Set(result.pairs.map(([i,j])=>`${i},${j}`));
      for(const key of keys)count.set(key,(count.get(key)||0)+1);
      let intersection=0;for(const key of keys)if(referenceKeys.has(key))intersection++;
      const union=referenceKeys.size+keys.size-intersection;
      scanResults.push({mismatch:config.mismatch,gap_open:config.open,score:result.score,pair_count:keys.size,jaccard:union?intersection/union:null,is_reference:config.mismatch===cfg.mismatch&&config.open===cfg.open});
    }
    const freq=new Map([...count].map(([key,value])=>[key,value/configs.length]));
    const stability=reference.pairs.length?reference.pairs.reduce((sum,[i,j])=>sum+(freq.get(`${i},${j}`)||0),0)/reference.pairs.length:null;
    const pairFrequency=[...count].map(([key,value])=>{const [index_a,index_b]=key.split(",").map(Number);return{index_a,index_b,count:value,frequency:value/configs.length}}).sort((x,y)=>x.index_a-y.index_a||x.index_b-y.index_b);
    const unstable=reference.pairs.map(([i,j])=>({index_a:i,index_b:j,frequency:freq.get(`${i},${j}`)||0})).filter(x=>x.frequency<1).sort((x,y)=>x.frequency-y.frequency||x.index_a-y.index_a||x.index_b-y.index_b);
    return{meta:{kind:"browser demonstration",simulated:options.simulated===true,seed:options.simulated?options.seed:null,definition:"Frequency among selected neighboring scoring configurations; not a confidence probability.",algorithm:"three-state affine-gap dynamic programming",alphabet:"DNA/IUPAC",scan_radius:radius},dataset:options.dataset??null,sequence_a:a,sequence_b:b,config:cfg,scan_configs:configs,scan_results:scanResults,reference:{score:reference.score,pairs:reference.pairs,start_a:reference.startA,end_a:reference.endA,start_b:reference.startB,end_b:reference.endB,has_tie_on_traceback:reference.hasTie},stability,pair_frequency:pairFrequency,unstable_reference_pairs:unstable,internal:{columns:reference.columns,freq}};
  }

  async function verifyCaseLibrary(library){
    if(library?.schema_version!==2||!library.records||!Array.isArray(library.cases))throw Error("案例库格式无效。");
    const entries=Object.entries(library.records);
    if(entries.length===0||library.cases.length===0)throw Error("案例库为空。");
    let hydrated=null;
    for(const [id,record] of entries){
      if(!/^NM_\d+\.\d+$/.test(record.accession)||!Number.isInteger(record.start)||!Number.isInteger(record.stop)||record.start<1||record.stop<record.start||record.stop-record.start+1>240||record.source_url!==`https://www.ncbi.nlm.nih.gov/nuccore/${record.accession}`)throw Error(`片段 ${id} 的 accession 或坐标无效。`);
      const hasSequence=typeof record.sequence==="string";
      if(hydrated!==null&&hydrated!==hasSequence)throw Error("案例库不能混合元数据与完整序列。");
      hydrated=hasSequence;
      if(!hasSequence){if(record.sha256!==undefined)throw Error(`片段 ${id} 缺少序列却含有哈希。`);continue}
      if(typeof crypto==="undefined"||!crypto.subtle)throw Error("浏览器不支持 SHA-256 校验；请使用 localhost 或 HTTPS 打开网页。");
      if(!/^[ACGT]+$/.test(record.sequence)||record.sequence.length!==record.stop-record.start+1)throw Error(`片段 ${id} 的序列或坐标无效。`);
      const digest=await crypto.subtle.digest("SHA-256",new TextEncoder().encode(record.sequence));
      const hash=Array.from(new Uint8Array(digest),value=>value.toString(16).padStart(2,"0")).join("");
      if(hash!==record.sha256)throw Error(`片段 ${id} 的 SHA-256 与数据清单不一致。`);
    }
    const ids=new Set();
    for(const item of library.cases){
      if(!library.records[item.a]||!library.records[item.b]||ids.has(item.id))throw Error(`案例 ${item.id} 的引用无效或重复。`);
      ids.add(item.id);
    }
    return entries.length;
  }

  function provenance(record){
    const {accession,gene,organism,start,stop,sha256,source_url}=record;
    return{accession,gene,organism,start,stop,sha256,source_url};
  }

  function loadCase(item){
    if(!caseLibrary)return;
    const a=caseLibrary.records[item.a],b=caseLibrary.records[item.b];
    if(!a.sequence||!b.sequence)return;
    $("seq-a").value=`>${a.accession}:${a.start}-${a.stop} ${a.gene}\n${a.sequence}`;
    $("seq-b").value=`>${b.accession}:${b.start}-${b.stop} ${b.gene}\n${b.sequence}`;
    for(const id of ["seq-a","seq-b"])$(id).dataset.simulated="false";
    selectedCase={item,a,b};
    run();
    if(typeof $("workspace").scrollIntoView==="function")$("workspace").scrollIntoView({behavior:"smooth"});
  }

  function renderCaseLibrary(library){
    const cards=$("case-cards");cards.replaceChildren();
    for(const item of library.cases){
      const a=library.records[item.a],b=library.records[item.b];
      const card=document.createElement("article");card.className="case-card";
      const group=document.createElement("span");group.className="case-group";group.textContent=item.group;
      const title=document.createElement("h3");title.textContent=item.title;
      const question=document.createElement("p");question.textContent=item.question;
      const source=document.createElement("p");source.className="case-source";
      for(const [label,record] of [["A",a],["B",b]]){
        const link=document.createElement("a");link.href=`https://www.ncbi.nlm.nih.gov/nuccore/${encodeURIComponent(record.accession)}`;
        link.target="_blank";link.rel="noopener noreferrer";link.textContent=`${label} ${record.accession}:${record.start}-${record.stop}`;
        if(record.sha256)link.title=`SHA-256 ${record.sha256}`;source.append(link,document.createElement("br"));
      }
      const button=document.createElement("button");button.type="button";button.disabled=!a.sequence||!b.sequence;button.textContent=button.disabled?"本地获取序列后可运行":"载入实验台";button.addEventListener("click",()=>loadCase(item));
      card.append(group,title,question,source,button);cards.append(card);
    }
    $("record-count").textContent=String(Object.keys(library.records).length);
    $("case-count").textContent=String(library.cases.length);
    $("run-library").disabled=!Object.values(library.records).every(record=>record.sequence);
  }

  async function loadCaseLibrary(){
    try{
      const local=typeof location!=="undefined"&&new URLSearchParams(location.search).get("local")==="1";
      const response=await fetch(local?"data/cases.local.json":"data/cases.json",{cache:"no-store"});
      if(!response.ok)throw Error(`案例数据请求失败（HTTP ${response.status}）。`);
      const library=await response.json();
      const verified=await verifyCaseLibrary(library);
      caseLibrary=library;renderCaseLibrary(library);
      $("case-status").textContent=local?`本地片段 SHA-256 已校验：${verified} 条 · ${library.cases.length} 个可运行案例`:`公开页面只提供 ${verified} 条 RefSeq 的版本与坐标；运行本地获取脚本后访问 ?local=1 可启用案例计算。`;
      $("case-status").classList.remove("error");
    }catch(error){$("case-status").textContent=`案例库不可用：${error.message}`;$("case-status").classList.add("error")}
  }

  function fmtScore(n){return Number.isInteger(n)?String(n):n.toFixed(3)}
  function showMessage(text,ok=false){const el=$("message");el.textContent=text;el.classList.toggle("ok",ok)}
  function renderAlignment(report){
    const root=$("alignment");root.replaceChildren();const columns=report.internal.columns;
    if(!columns.length){const p=document.createElement("p");p.className="empty";p.textContent="没有正得分的局部比对；稳定度不适用。";root.append(p);return}
    for(let start=0;start<columns.length;start+=56){
      const block=document.createElement("div");block.className="alignment-block";
      for(const field of ["a","b"]){const row=document.createElement("div");row.className="alignment-row";const label=document.createElement("span");label.className="row-name";label.textContent=field.toUpperCase();row.append(label);
        for(const col of columns.slice(start,start+56)){const span=document.createElement("span");span.className="base";span.textContent=col[field];if(col.a==="-"||col.b==="-")span.classList.add("gap");else{const f=report.internal.freq.get(`${col.i},${col.j}`)||0;span.classList.add(f>=.78?"high":f>=.45?"mid":"low");span.title=`A ${col.i+1} / B ${col.j+1} · ${Math.round(f*100)}%`}row.append(span)}block.append(row)}root.append(block)
    }
    const note=document.createElement("p");note.className="alignment-note";note.textContent=report.reference.has_tie_on_traceback?"检测到回溯路径上的并列最优转移；重复序列可能存在更多等分路径。":"颜色表示当前网格内的配对频率；未检测到的并列最优路径仍可能存在。";root.append(note);
  }

  function renderPlot(report){
    const canvas=$("pair-canvas"),ctx=canvas.getContext("2d"),w=canvas.width,h=canvas.height;
    ctx.clearRect(0,0,w,h);ctx.fillStyle="#fafdfb";ctx.fillRect(0,0,w,h);
    const left=42,right=16,top=16,bottom=35,innerW=w-left-right,innerH=h-top-bottom;
    ctx.strokeStyle="#d8e6e3";ctx.lineWidth=1;ctx.strokeRect(left,top,innerW,innerH);
    for(let i=1;i<5;i++){ctx.beginPath();ctx.moveTo(left+i*innerW/5,top);ctx.lineTo(left+i*innerW/5,top+innerH);ctx.moveTo(left,top+i*innerH/5);ctx.lineTo(left+innerW,top+i*innerH/5);ctx.stroke()}
    for(const pair of report.pair_frequency){const x=left+(pair.index_b+.5)/report.sequence_b.length*innerW,y=top+(pair.index_a+.5)/report.sequence_a.length*innerH;ctx.fillStyle=pair.frequency>=.78?"#158e83":pair.frequency>=.45?"#77c6aa":"#e3aa65";ctx.globalAlpha=.45+.55*pair.frequency;ctx.beginPath();ctx.arc(x,y,Math.max(2,Math.min(5,innerW/report.sequence_b.length*.5)),0,Math.PI*2);ctx.fill()}
    ctx.globalAlpha=1;ctx.fillStyle="#637d82";ctx.font="13px sans-serif";ctx.fillText("0",left,top+innerH+20);ctx.fillText(String(report.sequence_b.length),left+innerW-25,top+innerH+20);ctx.fillText(String(report.sequence_a.length),4,top+innerH);ctx.fillText("B",left+innerW/2,top+innerH+25);ctx.fillText("A",12,top+innerH/2);
    $("plot-note").textContent=`共出现 ${report.pair_frequency.length} 种索引配对。橙色：低频；绿色：较高频。圆点表示配对，不代表生物学置信度。`;
  }

  function renderSensitivity(report){
    const rows=$("scan-rows");rows.replaceChildren();
    for(const item of report.scan_results){
      const tr=document.createElement("tr");if(item.is_reference)tr.className="reference-row";
      for(const value of [item.mismatch,item.gap_open,fmtScore(item.score),item.pair_count,`${item.jaccard===null?"不适用":`${(item.jaccard*100).toFixed(1)}%`}${item.is_reference?" · 参考":""}`]){
        const td=document.createElement("td");td.textContent=String(value);tr.append(td);
      }
      rows.append(tr);
    }
    const container=$("unstable-pairs");container.replaceChildren();
    if(!report.unstable_reference_pairs.length){container.textContent=report.reference.pairs.length?"当前网格内，参考路径的全部配对均保持一致。":"当前参考比对没有可统计的残基配对。";return}
    for(const pair of report.unstable_reference_pairs.slice(0,8)){
      const chip=document.createElement("span");chip.className="pair-chip";
      chip.textContent=`A${pair.index_a+1}–B${pair.index_b+1} · ${(pair.frequency*100).toFixed(0)}%`;
      container.append(chip);
    }
  }

  function render(report){
    $("metric-score").textContent=fmtScore(report.reference.score);
    $("metric-stability").textContent=report.stability===null?"不适用":`${(report.stability*100).toFixed(1)}%`;
    $("metric-pairs").textContent=String(report.reference.pairs.length);
    $("metric-configs").textContent=String(report.scan_configs.length);
    $("result-meta").textContent=`${report.meta.simulated?"模拟序列":report.dataset?"RefSeq 案例":"用户输入序列"} · ${report.config.mode==="global"?"全局":"局部"}比对 · A ${report.sequence_a.length} nt / B ${report.sequence_b.length} nt · 所有结果由当前输入实时计算`;
    $("dataset-meta").textContent=report.dataset?`来源：${report.dataset.title}；A ${report.dataset.a.accession}:${report.dataset.a.start}-${report.dataset.a.stop}；B ${report.dataset.b.accession}:${report.dataset.b.start}-${report.dataset.b.stop}。片段 SHA-256 已在加载案例库时核验。`:report.meta.simulated?`本次为随机种子 ${report.meta.seed} 生成的模拟数据，不是测序数据。`:'用户输入数据：来源需由用户自行记录与核验。';
    renderAlignment(report);renderPlot(report);renderSensitivity(report);
    for(const id of ["export-json","export-csv","export-md"])$(id).disabled=false;
  }

  function download(name,mime,content){const blob=new Blob([content],{type:mime}),url=URL.createObjectURL(blob),a=document.createElement("a");a.href=url;a.download=name;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000)}
  function reportMarkdown(report){
    const percent=report.stability===null?"不适用":`${(report.stability*100).toFixed(1)}%`;
    const lines=[
      "# AlignScope 浏览器演示摘要", "", "## 研究问题", "在选定的比对参数邻域内，参考比对中的残基配对有多稳定？", "",
      "## 本次输入与方法", `- 数据类型：${report.meta.simulated?`模拟 DNA（随机种子 ${report.meta.seed}）`:report.dataset?"NCBI RefSeq 短片段案例":"用户提供的 DNA"}`,
      `- 序列长度：A ${report.sequence_a.length} nt；B ${report.sequence_b.length} nt`,
      ...(report.dataset?[`- 案例：${report.dataset.title}`,`- A 来源：${report.dataset.a.accession}:${report.dataset.a.start}-${report.dataset.a.stop}；SHA-256 ${report.dataset.a.sha256}`,`- B 来源：${report.dataset.b.accession}:${report.dataset.b.start}-${report.dataset.b.stop}；SHA-256 ${report.dataset.b.sha256}`]:[]),
      `- 比对模式：${report.config.mode==="global"?"全局":"局部"}；匹配 ${report.config.match}；错配 ${report.config.mismatch}；缺口开启 ${report.config.open}；缺口延伸 ${report.config.extend}`,
      `- 参数扫描：错配与缺口开启在参考值 ±${report.meta.scan_radius} 内取整数；有效组合 ${report.scan_configs.length} 组`, "",
      "## 浏览器实时计算结果", `- 参考比对得分：${fmtScore(report.reference.score)}`, `- 参考残基配对数：${report.reference.pairs.length}`,
      `- 参考配对平均出现频率：${percent}`, `- 频率低于 100% 的参考配对数：${report.unstable_reference_pairs.length}`, "",
      "| 错配 | 缺口开启 | 最优得分 | 配对数 | 相对参考路径 Jaccard |", "|---:|---:|---:|---:|---:|",
      ...report.scan_results.map(x=>`| ${x.mismatch} | ${x.gap_open} | ${fmtScore(x.score)} | ${x.pair_count} | ${x.jaccard===null?"不适用":`${(x.jaccard*100).toFixed(1)}%`} |`), "",
      "## 解释与限制", "这些数值仅描述本次输入和所选参数网格，不是统计置信度，也没有证明生物学正确性。不同评分参数的原始得分不可直接比较。重复序列可能存在未枚举的等分最优路径。Python 核心和部分 Biopython 得分对照已完成；正式论文实验仍须单独完成。", "",
      "## 后续验证与资料", "已用手算小样例及 Biopython PairwiseAligner 在指定配置下验证部分最优得分；固定 accession 的真实序列没有逐位金标准，不能据此声称方法优越。", "- Biopython 成对比对文档：https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html", "- NCBI HBB RefSeq：https://www.ncbi.nlm.nih.gov/nuccore/NM_000518.5", "- NCBI Hbb-bt RefSeq：https://www.ncbi.nlm.nih.gov/nuccore/NM_008220.5", "",
      "AI 工具辅助了项目设计与网页代码编写；项目作者须独立核验算法、数据与论文结论。", ""
    ];
    return lines.join("\n");
  }
  function run(){try{const a=parseSequence($("seq-a").value,"序列 A"),b=parseSequence($("seq-b").value,"序列 B"),cfg=readConfig();const radius=Number($("radius").value),simulated=$("seq-a").dataset.simulated==="true"&&$("seq-b").dataset.simulated==="true";const dataset=selectedCase?{id:selectedCase.item.id,title:selectedCase.item.title,a:provenance(selectedCase.a),b:provenance(selectedCase.b)}:null;const report=analyze(a,b,cfg,{radius,simulated,seed:simulated?Number($("seq-a").dataset.seed):null,dataset});lastReport=report;render(report);showMessage("分析完成；结果仅在当前浏览器中计算。",true)}catch(e){showMessage(e.message);lastReport=null;for(const id of ["export-json","export-csv","export-md"])$(id).disabled=true}}
  async function runLibrary(){
    if(!caseLibrary||!Object.values(caseLibrary.records).every(record=>record.sequence))return;
    const button=$("run-library");button.disabled=true;button.textContent="正在计算案例库…";
    await new Promise(resolve=>setTimeout(resolve,0));
    try{
      const cfg=readConfig(),results=[];
      for(const item of caseLibrary.cases){
        const recordA=caseLibrary.records[item.a],recordB=caseLibrary.records[item.b];
        const report=analyze(recordA.sequence,recordB.sequence,cfg,{radius:1});
        results.push({id:item.id,title:item.title,group:item.group,accession_a:recordA.accession,range_a:`${recordA.start}-${recordA.stop}`,accession_b:recordB.accession,range_b:`${recordB.start}-${recordB.stop}`,score:report.reference.score,pairs:report.reference.pairs.length,stability:report.stability});
      }
      lastLibraryResults=results;
      const rows=$("library-rows");rows.replaceChildren();
      for(const item of results){
        const row=document.createElement("tr");
        for(const value of [item.title,item.group,fmtScore(item.score),item.pairs,item.stability===null?"不适用":`${(item.stability*100).toFixed(1)}%`]){
          const cell=document.createElement("td");cell.textContent=String(value);row.append(cell);
        }
        rows.append(row);
      }
      $("library-results").hidden=false;$("export-library").disabled=false;
      showMessage(`案例库 ${results.length} 组比较已完成；结果仅基于当前评分参数。`,true);
    }catch(error){showMessage(`案例库计算失败：${error.message}`)}
    finally{button.disabled=false;button.textContent="运行全部案例（当前评分）"}
  }
  function invalidateLibraryResults(){lastLibraryResults=null;$("library-results").hidden=true;$("export-library").disabled=true}
  function random(seed){let x=(seed>>>0)||1;return()=>{x^=x<<13;x^=x>>>17;x^=x<<5;return(x>>>0)/4294967296}}
  function simulate(){const seed=Number($("seed").value);if(!Number.isInteger(seed)||seed<1||seed>4294967295){showMessage("随机种子须为 1 至 4294967295 的整数。");return}const r=random(seed),bases="ACGT";let a="",b="";for(let i=0;i<72;i++){const c=bases[Math.floor(r()*4)];a+=c;const u=r();if(u<.055)b+=bases[(bases.indexOf(c)+1+Math.floor(r()*3))%4];else if(u<.075){}else b+=c;if(r()<.025)b+=bases[Math.floor(r()*4)]}$("seq-a").value=`>simulated_reference_seed_${seed}\n${a}`;$("seq-b").value=`>simulated_query_seed_${seed}\n${b}`;for(const id of ["seq-a","seq-b"]){$(id).dataset.simulated="true";$(id).dataset.seed=String(seed)}selectedCase=null;showMessage(`已生成模拟序列，随机种子 ${seed}。`,true);run()}
  if (typeof document === "undefined") { module.exports={align,parseSequence,scanConfigs,substitution,analyze,reportMarkdown,verifyCaseLibrary}; return; }
  $("run").addEventListener("click",run);$("simulate").addEventListener("click",simulate);
  $("run-library").addEventListener("click",runLibrary);
  for(const id of ["mode","match","mismatch","gap-open","gap-extend"])$(id).addEventListener("change",invalidateLibraryResults);
  for(const id of ["seq-a","seq-b"])$(id).addEventListener("input",()=>{$(id).dataset.simulated="false";selectedCase=null});
  for(const [inputId,sequenceId,label] of [["file-a","seq-a","序列 A"],["file-b","seq-b","序列 B"]]){
    $(inputId).addEventListener("change",async event=>{
      const file=event.target.files?.[0];if(!file)return;
      try{
        if(file.size>65536)throw Error(`${label} 的文件超过 64 KiB；网页版最多处理 240 nt。`);
        const content=await file.text();parseSequence(content,label);
        $(sequenceId).value=content;$(sequenceId).dataset.simulated="false";selectedCase=null;showMessage(`已导入 ${label}：${file.name}。`,true);run();
      }catch(error){showMessage(error.message)}finally{event.target.value=""}
    });
  }
  $("export-json").addEventListener("click",()=>{if(!lastReport)return;const {internal,...publicReport}=lastReport;download("alignscope-report.json","application/json",JSON.stringify(publicReport,null,2))});
  $("export-csv").addEventListener("click",()=>{if(!lastReport)return;const rows=["index_a,index_b,count,frequency",...lastReport.pair_frequency.map(p=>`${p.index_a},${p.index_b},${p.count},${p.frequency}`)];download("alignscope-pair-frequency.csv","text/csv;charset=utf-8","\ufeff"+rows.join("\n"))});
  $("export-md").addEventListener("click",()=>{if(lastReport)download("alignscope-mentor-summary.md","text/markdown;charset=utf-8",reportMarkdown(lastReport))});
  $("export-library").addEventListener("click",()=>{
    if(!lastLibraryResults)return;
    const header="case_id,title,group,accession_a,range_a,accession_b,range_b,score,pairs,stability";
    const rows=lastLibraryResults.map(item=>[item.id,item.title,item.group,item.accession_a,item.range_a,item.accession_b,item.range_b,item.score,item.pairs,item.stability??""].map(value=>`"${String(value).replaceAll('"','""')}"`).join(","));
    download("alignscope-case-summary.csv","text/csv;charset=utf-8","\ufeff"+[header,...rows].join("\n"));
  });
  document.addEventListener("keydown",e=>{if(e.key==="Enter"&&(e.ctrlKey||e.metaKey)){e.preventDefault();run()}});
  simulate();
  loadCaseLibrary();
})();
