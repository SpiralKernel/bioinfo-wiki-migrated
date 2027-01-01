'use strict';
const Bio=(()=>{
const {items,topics,images}=catalog;
const $=(q,r=document)=>r.querySelector(q), $$=(q,r=document)=>[...r.querySelectorAll(q)];
const main=$('#main'),header=$('#header'),popup=$('#popup');
const byId=new Map(items.map(i=>[i.id,i])), topic=id=>topics.find(t=>t.id===id);
const group=id=>items.filter(i=>i.group===id);
const terms=group('terms'), categories=[...new Set(terms.map(i=>i.category))];
const pad=n=>String(n).padStart(2,'0');
const safe=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const ic=n=>icons[n]||'';
const button=(act,icon,label,attrs='')=>`<button type="button" data-act="${act}" aria-label="${safe(label)}" title="${safe(label)}" ${attrs}>${ic(icon)}</button>`;
function chapterHeading(title){
 const parts=title.match(/^(.{6,20}?[、：，])(.{7,26})$/u);
 if(!parts||Math.abs(parts[1].length-parts[2].length)>9)return safe(title);
 return safe(parts[1])+'<wbr><span class="titlepart">'+safe(parts[2])+'</span>'
}
const readUrl=i=>'#read/'+i.id;
const topicUrl=id=>'#topic/'+id;
const label=i=>i.group==='terms'?i.category:topic(i.group).title;
const art=id=>`<canvas data-plate="${id}" width="400" height="320" aria-hidden="true"></canvas>`;
const persist=(key,value)=>{try{localStorage.setItem('bio.coast.'+key,JSON.stringify(value))}catch{}};
const stored=(key,def)=>{try{return JSON.parse(localStorage.getItem('bio.coast.'+key))??def}catch{return def}};
const memory={saved:stored('saved',[]),recent:stored('recent',[]),sizes:stored('sizes',17),view:stored('view','grid'),position:stored('position',{})};
const pages={},pending={},assets={};
const reduced=matchMedia('(prefers-reduced-motion: reduce)');
const settle='cubic-bezier(.2,.8,.2,1)';
const canMove=()=>!reduced.matches && !!Element.prototype.animate;
let current=null,route='',section='',serial=0,index=null,toastTimer,scrollTimer,zoom=1,activeSlide=0,slides=[],selectedSearch=0;
function toast(text){
  const t=$('#toast');t.textContent=text;t.classList.add('show');clearTimeout(toastTimer);
  toastTimer=setTimeout(()=>t.classList.remove('show'),1700)
}
function loadScript(src){
  return assets[src]??=new Promise((resolve,reject)=>{
    const s=document.createElement('script');s.src=src;s.onload=resolve;s.onerror=()=>{delete assets[src];reject(new Error('加载失败 '+src))};document.head.append(s)
  })
}
function getPage(id){
  if(pages[id])return Promise.resolve(pages[id]);
  return pending[id]??=loadScript('pages/'+id+'.js').then(()=>pages[id])
}
function nav(){
  const from=$('nav .nav-mark')?.getBoundingClientRect();
  const onTerms=route==='terms'||current?.group==='terms', onImages=route==='images';
  const navlink=(url,title,active)=>`<a href="#${url}" ${active?'aria-current="page"':''}>${active?'<span aria-hidden="true" class="nav-mark"></span>':''}${title}</a>`;
  header.innerHTML=`<div class="frame top">
  <a href="#home" class="brand"><img width="40" height="40" src="mark.svg" alt="">BioWiki<span>.</span></a>
  <nav>${navlink('home','专题',!onTerms&&!onImages&&!['saved','recent'].includes(route))}${navlink('terms','关键词库',onTerms)}${navlink('images','插图库',onImages)}</nav>
  <div class="tools">${route==='home'?'':button('search','search','搜索')}
  <a href="#recent" aria-label="阅读记录" title="阅读记录" class="${route==='recent'?'selected':''}">${ic('clock-3')}<span>阅读记录</span></a>
  <a href="#saved" aria-label="我的收藏" title="我的收藏" class="${route==='saved'?'selected':''}">${ic('bookmark')}<span>我的收藏</span></a></div>
  </div><div id="progress"></div>`;
  const mark=$('nav .nav-mark');
  if(from && mark && canMove()){
    const to=mark.getBoundingClientRect();
    if(to.width && from.x!==to.x)mark.animate([
      {transform:`translateX(${from.x-to.x}px) scaleX(${from.width/to.width})`},
      {transform:'none'}
    ],{duration:300,easing:settle})
  }
}
const captions=[
 '数据格式 · 实验设计 · 统计基础','测序原理 · FASTQ · 变异检测','群体结构 · LD · 选择扫描',
 '关联分析 · 精细定位 · 共定位','RNA-seq · 表达量 · 多组学','育种值 · BLUP · 遗传评估',
 '序列比对 · 基因组组装 · 系统发育','调控网络 · 可变剪接 · 因果推断','结构预测 · 分子对接 · 蛋白设计',
 '扩增子 · 宏基因组 · 菌群分析','空间转录组 · 单细胞 · 多模态',
 '注意力机制 · 序列建模 · 多模态','单倍型组装 · 图基因组 · 结构变异',
 '蛋品质 · 遗传评估 · 多组学','染色质开放 · 甲基化 · Hi-C',
 '质谱检索 · 蛋白定量 · 代谢物鉴定','基因组分型 · 谱系 · 分子钟',
 '全长转录本 · RNA 修饰 · 翻译效率','代谢网络 · 通量分析 · 动态模型',
 'HLA · 免疫组库 · 新抗原','功能筛选 · 单细胞扰动 · 效应评估',
 '体细胞变异 · 克隆演化 · 液体活检','古生态 · 保存偏差 · 证据概率',
 'GO · 背景基因集 · GSEA','个体曲线 · 失访 · 多重插补',
 '森林图 · 研究权重 · 异质性','外部验证 · 校准 · 分布漂移'
];
function cards(){
  return topics.map(t=>`<a href="${topicUrl(t.id)}" class="topic-card">
    <div class="meta"><b>${t.id}</b><i></i>${group(t.id).length} 篇</div>
    ${art(t.id)}
    <div class="card-name"><h3>${safe(t.title.replace('GWAS与','GWAS 与 '))}</h3><p>${safe(captions[+t.id]||'')}</p></div>
    <div class="arrow">${ic('arrow-up-right')}</div></a>`).join('')
}
function home(){
  const start=items.find(i=>i.start);
  const tryIt=items.some(i=>i.explore)?'<a class="intro-link example-link" href="#examples"><span class="example-mark" aria-hidden="true"><i></i><i></i><i></i></span>互动例题</a>':'';
  const intro=start?'<a class="intro-link" href="'+readUrl(start)+'" title="'+safe(start.title)+'">'+ic('book-open')+'入门导读</a>':'';
  main.innerHTML=`<div class="frame home">
    <section class="hero"><canvas data-coast aria-hidden="true"></canvas>
    <div class="hero-text"><div class="eyebrow">BIOINFORMATICS</div>
    <h1>生物信息学<span class="latin">Wiki</span><em>.</em></h1>
    <div class="stats"><a href="#topics">${topics.length} 个专题</a><i></i>${items.length-terms.length} 篇文章<i></i><a href="#terms">${terms.length} 个词条</a><i></i><a href="#images">${images.length} 张插图</a></div>
    <button class="search-trigger" data-act="search">${ic('search')}<span>搜索文章、关键词或插图</span><kbd>${/Mac/.test(navigator.platform)?'⌘':'Ctrl'} K</kbd></button>
    </div></section>
    <section id="topics"><div class="sectionbar"><div class="topic-heading"><h2>专题目录</h2><div class="study-links">${intro}${tryIt}</div></div>
    <div class="switch" role="group" aria-label="专题视图">${button('grid','grid-2x2','网格视图')}${button('list','list','列表视图')}</div></div>
    <div class="cards">${cards()}</div></section></div>`;
  view(memory.view,false);Prints.draw(main)
}
// Keep the switch responsive even if the previous layout is still leaving.
let leaving;
async function view(v,animate=true){
  if(animate && memory.view===v)return;
  const cards=$('.cards'),list=v==='list',control=$('.switch');
  memory.view=v;persist('view',v);
  control.dataset.view=v;
  $$('button',control).forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.act===v)));
  leaving?.cancel();
  if(!animate || !canMove()){cards.classList.toggle('rows',list);return}
  if(cards.classList.contains('rows')===list)return;
  const exit=leaving=cards.animate([{opacity:1},{opacity:0,translate:'0 4px'}],
    {duration:85,easing:'ease-in',fill:'forwards'});
  try{await exit.finished}catch{return}
  exit.cancel();leaving=null;
  if(!cards.isConnected)return;
  cards.classList.toggle('rows',list);
  const visible=$$('.topic-card',cards).filter(card=>card.getBoundingClientRect().top<innerHeight+60);
  visible.forEach((card,i)=>card.animate([
    {opacity:0,translate:list?'14px 0':'0 14px'},
    {opacity:1,translate:'0 0'}
  ],{duration:260,delay:Math.min(i,6)*16,easing:settle,fill:'backwards'}))
}
function crumb(title,url='#home'){return `<a href="${url}" class="back">${ic('arrow-left')}<span>${safe(title)}</span></a>`}
function saveBtn(i){
 const active=memory.saved.includes(i.id);
 return button('save','bookmark',active?'取消收藏':'收藏',`data-id="${i.id}" aria-pressed="${active}" class="save"`)
}
function rows(arr,number=false){
  return arr.map(i=>`<div class="row"><a href="${readUrl(i)}">
    ${number?'<b>'+pad(i.order)+'</b>':''}
    <div>${number?'':'<small>'+safe(label(i))+'</small>'}<h3>${safe(i.title)}</h3></div></a>${saveBtn(i)}</div>`).join('')
}
function examplesPage(){
  const list=items.filter(i=>i.explore);
  main.innerHTML=`<div class="frame narrow exercise-index">${crumb('专题目录')}
    <div class="exercise-banner"><div><h1>互动例题<em>.</em></h1>
      <p>拖动滑块，看看换一个条件，结论会不会变。</p></div>${art('24')}</div>
    <div class="exercise-rows">${list.map(i=>`<a href="${readUrl(i)}/try" class="exercise-item">
      ${art(i.group)}<div><small>${safe(label(i))}</small><h2>${safe(i.title)}</h2></div>${ic('arrow-right')}</a>`).join('')}</div>
    </div>`;
  Prints.draw(main)
}
function topicPage(t){
  const lessons=group(t.id),sub=[...new Set(lessons.map(i=>i.category))];
  const figures=images.filter(f=>f.group===t.id);
  main.innerHTML=`<div class="frame narrow">${crumb('专题目录')}
    <div class="topiccover"><div><div class="eyebrow">专题 ${t.id}</div><h1>${safe(t.title)}<em>.</em></h1><div class="stats">${lessons.length} 篇文章${figures.length?`<i></i><a href="#images/${t.id}">${figures.length} 张插图 ${ic('arrow-up-right')}</a>`:''}</div></div>${art(t.id)}</div>
    ${sub.map(category=>(category?'<h2 class="subhead">'+safe(category)+'</h2>':'')+rows(lessons.filter(i=>i.category===category),true)).join('')}
    </div>`;
  Prints.draw(main)
}
function historyPage(key){
 const arr=memory[key].map(id=>byId.get(id)).filter(Boolean);
 main.innerHTML=`<div class="frame narrow">${crumb('专题目录')}<div class="sectionbar"><h1>${key==='saved'?'我的收藏':'阅读记录'}<sup>${arr.length}</sup></h1></div>
 ${arr.length?rows(arr):'<div class="empty">'+ic(key==='saved'?'bookmark':'clock-3')+(key==='saved'?'在文章或词条上点书签，就能在这里找到它。':'还没有阅读记录。')+'<a href="#home">浏览专题 →</a></div>'}</div>`
}
const normalized=s=>String(s).toLowerCase().replace(/[\s-]/g,'');
function match(i,q){return normalized([i.title,...i.aliases,i.summary,i.category].join(' ')).includes(q)}
const figIndex=new Map(images.map((f,i)=>[f.src,i]));
function figures(list){
 return list.map(f=>`<button class="figure" data-act="figure" data-fig="${figIndex.get(f.src)}"><span><img src="${f.src}" alt="" loading="lazy"></span><small>${safe(topic(f.group).title)}</small><strong>${safe(f.title)}</strong></button>`).join('')
}
function library(isArt,key){
 const options=isArt?topics.map(t=>[t.id,t.title]):categories.map((t,i)=>[String(i),t]);
 main.innerHTML=`<div class="frame library">${crumb('专题目录')}
 <div class="sectionbar"><h1>${isArt?'插图库':'关键词库'}<sup id="total"></sup></h1>
 <div class="filters"><label>${ic('search')}<input type="search" aria-label="筛选" placeholder="${isArt?'查找插图':'查找术语或别名'}"></label>
 <select aria-label="分类"><option value="">全部分类</option>${options.map(([v,t])=>`<option value="${v}">${safe(t)}</option>`).join('')}</select></div></div><div id="results"></div></div>`;
 const input=$('.filters input'),select=$('.filters select');
 select.value=key||'';
 input.value=filtersByRoute.get(route)||'';
 const filter=()=>{
   const q=normalized(input.value),k=select.value;
   const arr=isArt?images.filter(f=>(!k||f.group===k)&&normalized(f.title+byId.get(f.owner).title).includes(q)):
     terms.filter(i=>(!k||i.category===categories[+k])&&match(i,q));
   $('#total').textContent=arr.length;
   $('#results').innerHTML=!arr.length?'<div class="empty">没有匹配的内容</div>':isArt?'<div class="gallery">'+figures(arr)+'</div>':
     '<div class="terms">'+arr.map(i=>`<div class="term"><a href="${readUrl(i)}"><small>${safe(i.category)}</small><h3>${safe(i.title)}</h3><p>${safe(i.summary)}</p></a>${saveBtn(i)}</div>`).join('')+'</div>';
 };
 select.onchange=()=>{history.replaceState(history.state,'','#'+route+(select.value?'/'+select.value:''));lastHash=location.hash;filter()};
 input.oninput=()=>{filtersByRoute.set(route,input.value);filter()};filter()
}
function modal(kind,html){
 popup.className=kind;popup.innerHTML=html;
 if(!popup.open)popup.showModal();
 popup.scrollTop=0
}
function close(){popup.close()}
function showFigure(idx,arr){
 slides=arr||images.map((f,i)=>i);activeSlide=idx;zoom=1;
 const f=images[idx],owner=byId.get(f.owner);
 modal('viewer',`<div class="viewerbar"><strong>${safe(f.title)}</strong>
 <div>${button('out','zoom-out','缩小')}${button('reset','rotate-ccw','适应窗口')}${button('in','zoom-in','放大')}${button('close','x','关闭')}</div></div>
 <div class="stage"><img src="${f.src}" alt="${safe(f.title)}"></div>
 <div class="viewerbar"><a href="${readUrl(owner)}">${ic('book-open')}${safe(owner.title)}</a><div>${button('prev','chevron-left','上一张')}<span>${slides.indexOf(idx)+1} / ${slides.length}</span>${button('next','chevron-right','下一张')}</div></div>`);
 const stage=$('.stage'),img=$('img',stage);
 img.draggable=false;
 let start;
 stage.onpointerdown=e=>{if(zoom>1&&e.pointerType==='mouse'){start=[e.clientX,e.clientY,stage.scrollLeft,stage.scrollTop];stage.setPointerCapture(e.pointerId)}};
 stage.onpointermove=e=>{if(start){stage.scrollLeft=start[2]+start[0]-e.clientX;stage.scrollTop=start[3]+start[1]-e.clientY}};
 stage.onpointercancel=stage.onpointerup=()=>{start=null};
 img.ondblclick=e=>scale(zoom===1?2:1,e)
}
function scale(n,event){
 const stage=$('.stage'),img=$('img',stage);
 const r=stage.getBoundingClientRect(),x=event?event.clientX-r.left:stage.clientWidth/2,y=event?event.clientY-r.top:stage.clientHeight/2;
 const fx=(stage.scrollLeft+x)/stage.scrollWidth,fy=(stage.scrollTop+y)/stage.scrollHeight;
 zoom=Math.max(1,Math.min(5,n));
 img.style.width=img.style.height=zoom*100+'%';img.style.cursor=zoom===1?'zoom-in':'grab';
 stage.scrollLeft=stage.scrollWidth*fx-x;stage.scrollTop=stage.scrollHeight*fy-y
}
function turn(n){showFigure(slides[(slides.indexOf(activeSlide)+n+slides.length)%slides.length],slides)}
function search(){
 modal('finder',`<div class="query">${ic('search')}<input aria-label="搜索全站" placeholder="搜索文章、关键词或插图" autocomplete="off" type="text">${button('close','x','关闭搜索')}</div><div class="matches"></div>`);
 const input=$('.query input'),box=$('.matches');
 let results=[];
 function update(){
   const raw=input.value.toLowerCase().trim(),q=normalized(raw);selectedSearch=0;
   let hits=[];
   if(!q){
     const last=memory.recent.map(id=>byId.get(id)).filter(Boolean).slice(0,5);
     box.innerHTML=`<h4>常用检索</h4><div class="suggest">${['GWAS','连锁不平衡','单细胞','FASTQ','SuSiE'].map(s=>'<button>'+s+'</button>').join('')}</div>${last.length?'<h4>最近阅读</h4>'+last.map(i=>`<a href="${readUrl(i)}">${ic('clock-3')}${safe(i.title)}</a>`).join(''):''}`;
     $$('.suggest button',box).forEach(b=>b.onclick=()=>{input.value=b.textContent;input.focus();update()});
     results=[];return
   }
   for(const i of items){
     let score=normalized(i.title)===q?100:i.aliases.some(a=>normalized(a)===q)?94:normalized(i.title).includes(q)?86:match(i,q)?57:0;
     let snippet=i.summary;
     if(!score&&index){
       const start=index[i.id].indexOf(raw);
       if(start>=0){score=30;snippet='…'+index[i.id].slice(Math.max(0,start-21),start+85)}
     }
     if(score)hits.push({i,score,snippet});
   }
   for(const f of images)if(normalized(f.title).includes(q))hits.push({f,score:69});
   hits.sort((a,b)=>b.score-a.score);
   box.innerHTML=hits.length?hits.map(({i,f,snippet})=>f?
    `<button data-act="figure" data-fig="${figIndex.get(f.src)}">${ic('images')}<span>${safe(f.title)}<small>插图 · ${safe(topic(f.group).title)}</small></span></button>`:
    `<a href="${readUrl(i)}">${ic(i.group==='terms'?'library-big':'book-open')}<span>${safe(i.title)}<small>${i.group==='terms'?'词条':'文章'} · ${safe(label(i))}　${safe(snippet)}</small></span></a>`).join(''):
    '<div class="empty">'+(index?'没有找到相关内容':'正在检索全文…')+'</div>';
   results=[...box.children].filter(r=>r.matches('a,button'));results[0]?.classList.add('chosen');box.scrollTop=0
 }
 input.oninput=update;
 input.onkeydown=e=>{
   if(!results.length||e.isComposing)return;
   if(e.key==='Enter'){e.preventDefault();results[selectedSearch].click()}
   if(['ArrowUp','ArrowDown'].includes(e.key)){
     e.preventDefault();results[selectedSearch].classList.remove('chosen');
     selectedSearch=(selectedSearch+(e.key==='ArrowDown'?1:-1)+results.length)%results.length;
     results[selectedSearch].classList.add('chosen');results[selectedSearch].scrollIntoView({block:'nearest'})
   }
 };
 input.focus();update();if(!index)loadScript('search.js').then(update).catch(()=>toast('全文索引加载失败，仍可搜索标题'))
}

function readingTools(i){
 return `<div class="readtools">${button('outline','list-tree','文章目录')}${button('settings','type','阅读设置')}${saveBtn(i)}</div>`
}
function articleNav(i){
 const isTerm=i.group==='terms',arr=isTerm?items.filter(x=>x.refs.includes(i.id)&&x.group!=='terms'):group(i.group);
 return `<div class="chapters"><h4>${isTerm?'引用本文的专题':safe(topic(i.group).title)}</h4>
 ${arr.map(x=>`<a href="${readUrl(x)}" class="${i.id===x.id?'here':''}">${isTerm?'':'<span>'+pad(x.order)+'</span>'}${safe(x.title.split(/[：｜]/)[0])}</a>`).join('')}</div>`
}
function outline(i,page){
 return `<div class="toc"><h4>本页目录</h4>${page.toc.map(s=>`<a data-sec="${s.id}" href="${readUrl(i)}/${s.id}">${safe(s.title.replace(/(\\[a-z]+)|[{}]/gi,''))}</a>`).join('')}</div>`
}
function readingProgress(){
 if(!current||!$('.prose'))return;
 let idx=-1;
 $$('.prose h2').forEach((node,n)=>{if(node.getBoundingClientRect().top<155)idx=n});
 $$('.side .toc a').forEach((a,n)=>a.classList.toggle('here',n===idx));
 const progress=Math.min(1,scrollY/Math.max(1,document.documentElement.scrollHeight-innerHeight));
 $('#progress').style.transform='scaleX('+progress+')';
 $('.backtop')?.classList.toggle('shown',scrollY>600);
 const id=current.id;
 if(scrollY<50&&$('.resume'))return;
 memory.position[id]=Math.round(scrollY);
 clearTimeout(scrollTimer);scrollTimer=setTimeout(()=>persist('position',memory.position),180)
}
function jump(){
 const el=section&&document.getElementById(section);
 if(el)el.scrollIntoView();else scrollTo(0,0)
}
// Obsidian callouts remain ordinary quotes when read as plain Markdown.
function readingNotes(prose){
 const names={question:'想一想',example:'看例子',tip:'提示',caution:'注意',warning:'注意',note:'说明',important:'要点',info:'补充',abstract:'导读'};
 for(const quote of $$('blockquote',prose)){
   const first=quote.firstElementChild,node=first?.firstChild;
   if(first?.tagName!=='P'||node?.nodeType!==Node.TEXT_NODE)continue;
   const m=node.data.match(/^\[!(\w+)\]([-+]?)[ \t]*([^\n]*)\n?/);
   const kind=m?.[1]?.toLowerCase();
   if(!m||!Object.hasOwn(names,kind))continue;
   node.deleteData(0,m[0].length);
   if(!first.textContent.trim()&&!first.querySelector('img'))first.remove();
   const heading=m[3].trim()||names[kind];
   if(m[2]){
     const panel=document.createElement('details'),summary=document.createElement('summary');
     panel.open=m[2]==='+';panel.className='study-note';summary.textContent=heading;
     quote.before(panel);panel.append(summary,...quote.childNodes);quote.remove();
   }else{
     const tag=document.createElement('b');tag.textContent=heading;tag.className='note-tag';
     quote.dataset.note=kind;quote.prepend(tag)
   }
 }
 for(const code of $$('.codebox',prose)){
   const rows=$('code',code).textContent.trimEnd().split('\n').length;
   if(rows<18||code.closest('details'))continue;
   const panel=document.createElement('details'),summary=document.createElement('summary');
   panel.className='long-code';
   const name=$('div',code).firstChild?.textContent.trim()||'';
   summary.textContent='查看'+(name?' '+({r:'R',python:'Python',bash:'Bash'}[name]||name)+' ':'')+'代码 · '+rows+' 行';
   code.before(panel);panel.append(summary,code)
 }
 for(const table of $$('.tablewrap',prose)){
   table.setAttribute('tabindex','0');
   table.setAttribute('role','region');
   table.setAttribute('aria-label','表格，超出宽度时可横向滚动');
 }
}
async function reader(i,run){
 const isTerm=i.group==='terms',pos=memory.position[i.id]||0;
 const [page]=await Promise.all([getPage(i.id),loadScript('katex.min.js')]);if(run!==serial)return;
 const next=isTerm?null:group(i.group)[i.order];
 const related=i.refs.map(id=>byId.get(id)).filter(it=>it?.group==='terms');
 const pics=images.filter(f=>f.owner===i.id);
 const cat=isTerm?'关键词库':topic(i.group).title;
 const parent=isTerm?'#terms':topicUrl(i.group);
 main.innerHTML=`<div class="frame reader">
 <div class="readerbar">${crumb(cat,parent)}${readingTools(i)}</div>
 <div class="reading">
 <aside class="side left">${articleNav(i)}</aside>
 <article>
 <div class="chapter-title ${isTerm?'short':''}"><div class="eyebrow">${isTerm?'词条　/　'+safe(i.category):'专题 '+i.group+'　 /　 '+pad(i.order)}</div><h1>${chapterHeading(i.title)}</h1>${isTerm?'':art(i.group)}
 <div class="meta">${i.updated?safe(i.updated)+' 更新':''}
 ${pics.length?`<button data-act="photos">${ic('images')}${pics.length} 张插图</button>`:''}
 ${related.length?`<button data-act="related">${ic('library-big')}${related.length} 个词条</button>`:''}
 ${pos>450&&!section?`<button class="resume" data-act="resume" data-pos="${pos}">继续上次阅读 ${ic('arrow-right')}</button>`:''}
 </div></div>
 <div class="prose">${page.html}</div>
 <a class="next" href="${next?readUrl(next):parent}"><div><small>${next?'下一篇':'返回'}</small>${safe(next?.title||cat)}</div>${ic('arrow-right')}</a>
 </article>
 <aside class="side right">${outline(i,page)}</aside>
 </div></div>${button('top','arrow-up','回到顶部','class="backtop"')}`;
 Prints.draw(main);
 const prose=$('.prose');
 prose.style.fontSize=memory.sizes+'px';
 readingNotes(prose);
 const lead=$('.prose > blockquote:first-child:not([data-note])');
 if(lead&&!isTerm&&lead.textContent.length>145){
   const details=document.createElement('details');details.innerHTML='<summary>章节导读</summary>';
   lead.before(details);details.append(lead)
 }
 $$('.formula',prose).forEach(el=>katex.render(el.textContent,el,{displayMode:el.classList.contains('display'),strict:false,throwOnError:false}));
 $$('.prose img[data-zoom]').forEach(img=>{
   const b=document.createElement('button');b.className='plate';b.dataset.act='figure';b.dataset.fig=figIndex.get(img.getAttribute('src'));
   b.setAttribute('aria-label','放大 '+img.alt);img.before(b);b.append(img);
   const wrap=b.parentElement,cap=wrap?.nextElementSibling;
   if(wrap?.tagName==='P'&&cap?.matches('p')&&cap.childNodes.length===1&&cap.firstElementChild?.tagName==='EM'){
     const fig=document.createElement('figure'),desc=document.createElement('figcaption');
     desc.append(...cap.firstElementChild.childNodes);wrap.before(fig);fig.append(b,desc);
     cap.remove();if(!wrap.textContent.trim()&&!wrap.children.length)wrap.remove()
   }
 });
 if (i.explore && typeof FieldExamples!=='undefined') FieldExamples.mount(i.explore,prose,readUrl(i));
 const diagrams=$$('.diagram',prose);
 if(diagrams.length){
   await loadScript('mermaid.min.js');
   if(run!==serial)return;
   mermaid.initialize({startOnLoad:false,securityLevel:'strict',theme:'neutral',fontFamily:'sans-serif',suppressErrorRendering:true});
   for(const [n,el] of diagrams.entries()){
     try{const r=await mermaid.render('flow'+run+'x'+n,el.textContent);el.innerHTML=r.svg}
     catch{el.style.whiteSpace='pre-wrap'}
   }
 }
 if(run!==serial)return;
 memory.recent=[i.id,...memory.recent.filter(id=>id!==i.id)].slice(0,60);persist('recent',memory.recent);
 await document.fonts.ready;if(run!==serial)return;
 jump();if(!pos||section)readingProgress();
}
function quick(id){
 const i=byId.get(id);if(!i)return;
 modal('quick',`<div class="popbar"><small>${safe(i.category)}</small>${button('close','x','关闭')}</div><h2>${safe(i.title)}</h2>
 <p>${safe(i.summary)}</p><div class="quickbar"><a href="${readUrl(i)}">阅读完整词条 ${ic('arrow-right')}</a>${saveBtn(i)}</div>`)
}
function switchSave(id){
 const active=memory.saved.includes(id);
 memory.saved=active?memory.saved.filter(v=>v!==id):[id,...memory.saved];persist('saved',memory.saved);
 for(const b of $$('.save').filter(b=>b.dataset.id===id)){
   b.setAttribute('aria-pressed',String(!active));
   b.setAttribute('aria-label',b.title=active?'收藏':'取消收藏');
   if(canMove())$('svg',b).animate([{scale:'.82'},{scale:'1.19',offset:.45},{scale:'1'}],{duration:260,easing:settle})
 }
 if(route==='saved')historyPage('saved');
 toast(active?'已取消收藏':'已加入收藏')
}
function popList(title,html){
 modal('sheet',`<div class="popbar"><h3>${title}</h3>${button('close','x','关闭')}</div>${html}`)
}
const actions={
 search,top:()=>scrollTo({top:0,behavior:matchMedia('(prefers-reduced-motion: reduce)').matches?'instant':'smooth'}),
 grid:()=>view('grid'),list:()=>view('list'),close,save:b=>switchSave(b.dataset.id),
 figure:b=>{
   let arr=$$('[data-fig]',b.closest('dialog')||main).map(v=>Number(v.dataset.fig));
   showFigure(+b.dataset.fig,arr)
 },
 prev:()=>turn(-1),next:()=>turn(1),in:()=>scale(zoom+.5),out:()=>scale(zoom-.5),reset:()=>scale(1),
 outline:()=>popList('目录',outline(current,pages[current.id])+articleNav(current)),
 photos:()=>popList('本篇插图','<div class="gallery">'+figures(images.filter(f=>f.owner===current.id))+'</div>'),
 related:()=>popList('关联词条',rows(current.refs.map(id=>byId.get(id)).filter(it=>it?.group==='terms'))),
 resume:b=>{scrollTo(0,Number(b.dataset.pos));b.remove()},
 settings:()=>{
   modal('quick',`<div class="popbar"><h3>正文字号</h3>${button('close','x','关闭')}</div><div class="sizes">${[15,17,19,21].map(n=>`<button data-act="size" aria-pressed="${n===memory.sizes}">${n}</button>`).join('')}</div>`)
 },
 size:b=>{memory.sizes=Number(b.textContent);persist('sizes',memory.sizes);$('.prose').style.fontSize=memory.sizes+'px';close()}
};
// Use a clipped layer so touch feedback never alters the button label or icon.
document.addEventListener('pointerdown',e=>{
 if(e.button!==0 || !e.isPrimary || !canMove())return;
 const host=e.target.closest('.back,.intro-link,.switch button,.search-trigger,.topic-card,.save,.readtools button,.suggest button');
 if(!host)return;
 const box=host.getBoundingClientRect(),x=e.clientX-box.left,y=e.clientY-box.top;
 const r=Math.hypot(Math.max(x,box.width-x),Math.max(y,box.height-y));
 const wave=document.createElement('span');
 wave.className='wave';wave.setAttribute('aria-hidden','true');
 wave.style.cssText=`left:${x-r}px;top:${y-r}px;width:${r*2}px;height:${r*2}px`;
 host.append(wave);
 const effect=wave.animate([{transform:'scale(.06)',opacity:.14},{opacity:.08,offset:.5},{transform:'scale(1)',opacity:0}],
   {duration:420,easing:'cubic-bezier(.25,.55,.35,1)'});
 effect.onfinish=effect.oncancel=()=>wave.remove()
},{passive:true});
let returningTo='';
document.addEventListener('click',async e=>{
 const el=e.target.closest('button,a');
 if(!el)return;
 if(el.dataset.act){actions[el.dataset.act](el);return}
 if(el.hasAttribute('data-copy')){
   try{await navigator.clipboard.writeText($('code',el.closest('.codebox')).textContent);toast('代码已复制')}
   catch{const r=document.createRange();r.selectNodeContents($('code',el.closest('.codebox')));getSelection().removeAllRanges();getSelection().addRange(r);toast('已选中代码，可手动复制')}return
 }
 if(el.dataset.term&&!e.metaKey&&!e.ctrlKey&&!e.shiftKey){
   e.preventDefault();quick(el.dataset.term);return
 }
 if(el.tagName==='A'&&el.hash&&el.getAttribute('href').startsWith('#')){
   if(!e.metaKey&&!e.ctrlKey&&!e.shiftKey&&!e.altKey) returningTo=el.matches('.back')?el.hash:'';
   if(popup.open)close();
   if(el.hash===location.hash){e.preventDefault();jump()}
 }
});
popup.addEventListener('click',e=>{
 if(e.target!==popup)return;
 const r=popup.getBoundingClientRect();
 if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)close()
});
popup.onclose=()=>{popup.innerHTML='';popup.className=''};
document.addEventListener('keydown',e=>{
 if(((e.metaKey||e.ctrlKey)&&e.key.toLowerCase()==='k')||(e.key==='/'&&!popup.open&&!e.target.matches('input,textarea,select'))){
   e.preventDefault();search()
 }else if(popup.open&&popup.classList.contains('viewer')){
   if(e.key==='ArrowLeft')turn(-1);if(e.key==='ArrowRight')turn(1)
 }
});
let frame=0;
window.addEventListener('scroll',()=>{
 if(!current||frame)return;frame=requestAnimationFrame(()=>{frame=0;readingProgress()})
},{passive:true});
window.addEventListener('pagehide',()=>persist('position',memory.position));
const positions=new Map();
const filtersByRoute=new Map();
let lastHash='';
async function render(e){
 const run=++serial;
 if(popup.open)close();
 const old=current,hash=location.hash,previous=lastHash;
 const returning=returningTo===hash && !!hash;returningTo='';
 let [kind,key,sec]=hash.slice(1).split('/');
 if(!kind||kind==='topics')kind='home';
 if(kind!==route&&(!positions.has(hash)||!e?.state?.bioEntry))filtersByRoute.delete(kind);
 const revisiting=Boolean(e?.state?.bioEntry);
 if(!revisiting)history.replaceState({bioEntry:true},'');
 if(lastHash)positions.set(lastHash,scrollY);
 if(lastHash==='#topics')positions.set('#home',scrollY);
 lastHash=hash||'#home';
 current=kind==='read'?byId.get(key):null;section=sec||'';
 if(old&&old===current&&$('.prose')){
   if(revisiting&&positions.has(hash))scrollTo(0,positions.get(hash));else jump();
   return
 }
 route=kind;nav();
 main.innerHTML='';scrollTo(0,0);
 let title='';
 try{
   if(kind==='home'){home();if(hash==='#topics')$('#topics').scrollIntoView()}
   else if(kind==='examples'){title='互动例题';examplesPage()}
   else if(kind==='topic'&&topic(key)){title=topic(key).title;topicPage(topic(key))}
   else if(kind==='terms'||kind==='images'){title=kind==='terms'?'关键词库':'插图库';library(kind==='images',key)}
   else if(['saved','recent'].includes(kind)){title=kind==='saved'?'我的收藏':'阅读记录';historyPage(kind)}
   else if(current){title=current.title;await reader(current,run)}
   else throw Error('页面不存在');
   if(run!==serial)return;
   document.title=(title||'生物信息学')+' · BioWiki';
   if((revisiting||returning)&&positions.has(lastHash)&&!section)scrollTo(0,positions.get(lastHash));
   if(previous && !section && canMove()){
     const back=returning||revisiting;
     const panel=$('.frame',main);
     panel?.animate([{opacity:.55,translate:back?'-8px 0':'0 10px'},{opacity:1,translate:'0 0'}],
       {duration:230,easing:settle});
     if(back){
       const origin=$$('.topic-card,.row>a').find(a=>a.hash===previous);
       if(origin){
         const bg=getComputedStyle(origin).backgroundColor;
         origin.animate([{backgroundColor:'#e5e9ec'},{backgroundColor:bg}],{duration:650,easing:'ease-out'})
       }
     }
   }
 }catch(err){
   console.error(err);main.innerHTML='<div class="empty">页面加载失败。<a href="#home">返回专题目录</a></div>'
 }
}
history.scrollRestoration='manual';
window.addEventListener('popstate',render);
if(document.body.dataset.dev)setInterval(async()=>{
 try{const res=await fetch('/__version');if(res.ok&&await res.text()!==document.body.dataset.dev)location.reload()}catch{}
},1500);
queueMicrotask(()=>render());
return {page:(id,p)=>pages[id]=p,index:data=>index=data};
})();
