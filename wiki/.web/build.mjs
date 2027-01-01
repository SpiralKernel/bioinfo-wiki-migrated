import fs from 'node:fs';
import path from 'node:path';
import http from 'node:http';
import {createHash} from 'node:crypto';
import {createRequire} from 'node:module';
import {fileURLToPath} from 'node:url';
const here=path.dirname(fileURLToPath(import.meta.url));
process.chdir(here);
const vendor=process.env.BIO_DEPS || here;
const load=createRequire(path.join(vendor,'package.json'));
const MarkdownIt=load('markdown-it'), yaml=load('js-yaml'), katex=load('katex'), hl=load('highlight.js');
const source=path.resolve('..');
const out=path.resolve('dist');
const read=f=>fs.readFileSync(f,'utf8');
const write=(f,data)=>{const dest=path.join(out,f);fs.mkdirSync(path.dirname(dest),{recursive:true});fs.writeFileSync(dest,data)};
const asset=(name,dest)=>write(dest,fs.readFileSync(path.join(vendor,'node_modules',name)));
const hash=s=>createHash('sha256').update(s).digest('hex').slice(0,14);
const plain=s=>String(s).replace(/\[([^\]]+)\]\([^)]+\)/g,'$1').replace(/[`$*#>]/g,'').replace(/\s+/g,' ').trim();
const byName=(a,b)=>a.localeCompare(b,'zh-CN',{numeric:true});
const list=folder=>fs.readdirSync(path.join(source,folder),{withFileTypes:true}).filter(f=>!f.name.startsWith('.')&&!f.isSymbolicLink());
// A private checkout may keep notes that must not enter the site, including its search index.
const localNotesFile = path.join(here, 'local-only.json');
const localNotes = new Set(fs.existsSync(localNotesFile) ? JSON.parse(read(localNotesFile)) : []);
function pages(folder){
  return list(folder).flatMap(f=>f.isDirectory() ? (f.name==='assets'?[]:pages(folder+'/'+f.name)) :
    f.name.endsWith('.md')&&f.name!=='README.md'&&!localNotes.has(folder+'/'+f.name)?[folder+'/'+f.name]:[]);
}
const md=new MarkdownIt({html:false,breaks:false});
const esc=md.utils.escapeHtml;
// Chinese punctuation next to ** need not be separated by spaces in the vault.
md.inline.ruler.before('emphasis','cjk-strong',(s,silent)=>{
  const p=s.pos;
  if(silent||s.src.slice(p,p+2)!=='**'||s.src[p+2]==='*')return false;
  for(let k=0;k<2;k++){
    s.push('text','',0).content='*';
    s.delimiters.push({marker:42,length:2,token:s.tokens.length-1,end:-1,
      open:/\S/.test(s.src[p+2]||''),close:/\S/.test(s.src[p-1]||'')});
  }
  s.pos+=2;return true;
});
const rules=md.renderer.rules;
const render=(tokens,i,opts,env,self)=>self.renderToken(tokens,i,opts);
let routes,images,counts;
function resolveLink(from,href){
  const rel=decodeURIComponent(href.split('#')[0]);
  return path.posix.normalize(path.posix.join(path.posix.dirname(from),rel));
}
rules.link_open=(tokens,i,opts,env,self)=>{
  const t=tokens[i], url=t.attrGet('href');
  if(/^https?:/i.test(url)){
    t.attrSet('target','_blank');t.attrSet('rel','noopener noreferrer');
  }else if(!url.startsWith('#')){
    const dest=resolveLink(env.file,url),route=routes.get(dest);
    if(!route){
      counts.missingLinks++;
      console.warn('待补链接',env.file,'→',dest);
      t.tag='span';t.attrs=[];
      tokens.slice(i+1).find(k=>k.type==='link_close').tag='span';
      return render(tokens,i,opts,env,self);
    }
    t.attrSet('href','#'+route);counts.links++;
    if(route.startsWith('read/')){
      env.refs.add(route.slice(5));
      if(dest.startsWith('关键词库/'))t.attrSet('data-term',route.slice(5));
    }
  }
  return render(tokens,i,opts,env,self);
};
rules.image=(tokens,i,opts,env)=>{
  const t=tokens[i], dest=resolveLink(env.file,t.attrGet('src'));
  if(!/^\d+-[^/]+\/(?:[^/]+\/)*assets\/[^/]+\.svg$/i.test(dest))throw Error('请检查图片路径 '+dest);
  const abs=path.resolve(source,dest);
  if(!fs.existsSync(abs)){
    counts.missingImages++;console.warn('待补插图',dest);
    return '<small class="pending-figure">待配图 · '+esc(t.content)+'</small>';
  }
  if(fs.realpathSync(abs)!==abs)throw Error('图片路径包含软链接 '+dest);
  const src='images/'+hash(dest)+'.svg';
  const title=plain(t.content)||env.title;
  const svg=read(abs);
  const [,w,h]=svg.match(/viewBox="0 0 ([\d.]+) ([\d.]+)"/)||[];
  const size=w&&h?' width="'+w+'" height="'+h+'"':'';
  write(src,svg);
  images.push({src,title,owner:env.id,group:env.group});
  return '<img src="'+src+'" alt="'+esc(title)+'"'+size+' data-zoom loading="lazy" decoding="async">';
};
rules.heading_open=(tokens,i,o,env,self)=>{
  if(tokens[i].tag==='h2'){
    const id='s'+env.toc.length;
    tokens[i].attrSet('id',id);
    env.toc.push({id,title:plain(tokens[i+1].content).replace(/\^\{?2\}?/g,'²').replace(/\\(?:mathrm|text|mathbf)\{([^}]*)\}/g,'$1').replace(/\\(alpha|beta|pi|theta|lambda)\b/g,(_,key)=>({alpha:'α',beta:'β',pi:'π',theta:'θ',lambda:'λ'})[key])});
  }
  return render(tokens,i,o,env,self);
};
rules.fence=(tokens,i)=>{
  const {info,content}=tokens[i],lang=info.trim().split(/\s/)[0];
  if(lang==='mermaid'){counts.diagrams++;return '<div class="diagram">'+esc(content)+'</div>'}
  const code=hl.getLanguage(lang)?hl.highlight(content,{language:lang,ignoreIllegals:true}).value:esc(content);
  return '<div class="codebox"><div>'+esc(lang||'text')+'<button data-copy type="button">复制</button></div><pre><code>'+code+'</code></pre></div>';
};
rules.table_open=()=>'<div class="tablewrap"><table>';
rules.table_close=()=>'</table></div>';
// Parse dollar delimiters only in inline text. Fenced and inline code stay untouched.
md.inline.ruler.before('escape','dollars',(s,silent)=>{
  const p=s.pos;
  if(s.src[p]!=='$')return false;
  const delim=s.src[p+1]==='$'?'$$':'$';
  let end=p+delim.length;
  do{end=s.src.indexOf(delim,end);if(end<0)return false;
    if(s.src[end-1]!=='\\')break;end++;
  }while(true);
  const expr=s.src.slice(p+delim.length,end);
  if(!expr.trim()||(delim==='$'&&expr.includes('\n')))return false;
  if(!silent){const t=s.push('math','',0);t.content=expr.trim();t.block=delim==='$$'}
  s.pos=end+delim.length;return true;
});
rules.math=(ts,i,o,env)=>{
  const t=ts[i];counts.math++;
  t.content=t.content.replaceAll('\\text{ µm}','\\,\\mu\\mathrm{m}');
  try{katex.renderToString(t.content,{strict:false,displayMode:t.block})}
  catch(err){counts.errors++;console.warn(env.file,err.message.slice(0,160))}
  return '<span class="formula'+(t.block?' display':'')+'">'+esc(t.content)+'</span>';
};
function build(){
  routes=new Map([['README.md','home'],['关键词库/README.md','terms']]);images=[];
  counts={links:0,math:0,errors:0,diagrams:0,missingLinks:0,missingImages:0};
  const topics=[],items=[],search={},input=new Map();
  const folders=list('').filter(f=>f.isDirectory()&&/^\d+-/.test(f.name)).map(f=>f.name).sort(byName);
  for(const folder of [...folders,'关键词库']){
    const term=folder==='关键词库',group=term?'terms':folder.split('-')[0];
    const nav=folder+'/README.md';
    const order=fs.existsSync(path.join(source,nav))?read(path.join(source,nav)):'';
    if(!term){
      topics.push({id:group,title:folder.slice(group.length+1)});
      routes.set(nav,'topic/'+group);
    }
    const rank=f=>{let i=order.indexOf('('+f.slice(folder.length+1)+')');return i<0?Infinity:i};
    const files=pages(folder).sort((a,b)=>(term?0:rank(a)-rank(b))||byName(a,b));
    for(const [index,file] of files.entries()){
      const id=hash(file);
      let src=read(path.join(source,file)).replace(/\r\n/g,'\n');
      const fm=src.match(/^---\n([\s\S]*?)\n---\n/);
      const meta=fm?yaml.load(fm[1],{schema:yaml.JSON_SCHEMA}):{};
      if(fm)src=src.slice(fm[0].length);
      const h1=src.match(/^\s*#\s+(.+)$/m);
      const title=plain(meta.title||h1?.[1]||path.basename(file,'.md')).replace(/^\d{1,2}\s*[.｜、]\s*/,'').replace(/_\{([A-Z]+)\}/g,'$1');
      src=src.replace(/^\s*#\s+[^\n]+\n/,'').trim();
      const category=meta.category||meta.subtopic||(term?meta.topic:'')||(file.split('/').length>2?file.split('/')[1]:'');
      const aliases=Array.isArray(meta.aliases)?meta.aliases.map(String):[];
      const summary=plain(meta.summary||src.split('\n').find(l=>l.length>20&&!l.startsWith('#'))||'').replace(/^(本篇定位|核心定位|本章定位)\s*[：:]\s*/,'').slice(0,230);
      const row={id,group,title,category,aliases,summary,updated:meta.updated||'',order:index+1};
      if(!term&&meta.start===true)row.start=true;
      if(!term && typeof meta.explore==='string')row.explore=meta.explore;
      items.push(row);routes.set(file,'read/'+id);input.set(id,{file,src});
      search[id]=plain(src).toLowerCase();
    }
  }
  // Two chapter links in the Transformer notes use alternate GWAS filenames.
  // Exact filenames always take precedence if the corresponding notes appear.
  for(const [alias,target] of [
    ['05-精细定位SuSiE与共定位MR整合.md','05-分子QTL共定位SMR与TWAS机制整合.md'],
    ['06-通路基因集LDSC与多基因评分PRS.md','06-候选靶基因映射通路富集LDSC与多基因风险评分.md']
  ]){
    const dir='03-GWAS与Post-GWAS/';
    if(!routes.has(dir+alias)&&routes.has(dir+target))routes.set(dir+alias,routes.get(dir+target));
  }
  for(const row of items){
    const {file,src}=input.get(row.id);
    const env={...row,file,toc:[],refs:new Set()};
    // Protect literal bars inside table cells and display math from block parsing.
    const prepared=src.replace(/^\|.*$/gm,line=>line.replace(/(\$\$?|\x60)(.+?)\1/g,
      match=>match.replace(/(?<!\\)\|/g,'\\|')))
      .replace(/^([ ]*)\$\$\s*\n([\s\S]*?)\n[ ]*\$\$[ ]*$/gm,(_,indent,math)=>indent+'$$'+math.replace(/\n/g,' ')+'$$')
      .replace(/\*\*\x60(E = K [^\x60\n$]+)\$\*\*/g,(_,eq)=>'**$'+eq+'$**')
      .replace(/^> \[!(NOTE|TIP|IMPORTANT|WARNING|CAUTION)\]/gm,(_,t)=>'> **'+({NOTE:'说明',TIP:'提示',IMPORTANT:'重点',WARNING:'注意',CAUTION:'注意'})[t]+'**　');
    const html=md.render(prepared,env);
    row.refs=[...env.refs];
    write('pages/'+row.id+'.js','Bio.page('+JSON.stringify(row.id)+','+JSON.stringify({html,toc:env.toc})+');');
  }
  write('catalog.js','const catalog='+JSON.stringify({items,topics,images})+';');
  write('search.js','Bio.index('+JSON.stringify(search)+');');
  const icons={};
  for(const name of 'search arrow-up-right arrow-right arrow-left arrow-up chevron-left chevron-right chevron-down x bookmark clock-3 book-open library-big images panels-top-left grid-2x2 list list-tree check type zoom-in zoom-out rotate-ccw expand menu corner-down-left text-search external-link'.split(' ')){
    icons[name]=read(path.join(vendor,'node_modules/lucide-static/icons',name+'.svg')).replace(/<!--[\s\S]*?-->/g,'').replace('<svg ','<svg aria-hidden="true" ');
  }
  write('icons.js','const icons='+JSON.stringify(icons)+';');
  for(const f of ['index.html','ui.css','app.js','prints.js','examples.js','mark.svg'])if(fs.existsSync(f))write(f,read(f));
  asset('katex/dist/katex.min.js','katex.min.js');asset('katex/dist/katex.min.css','katex.min.css');
  for(const f of fs.readdirSync(path.join(vendor,'node_modules/katex/dist/fonts')))if(f.endsWith('.woff2'))asset('katex/dist/fonts/'+f,'fonts/'+f);
  asset('mermaid/dist/mermaid.min.js','mermaid.min.js');
  for(const name of ['katex','lucide-static','mermaid','highlight.js']){
    const license=fs.readdirSync(path.join(vendor,'node_modules',name)).find(s=>/^licen[cs]e(\.|$)/i.test(s));
    if(license)asset(name+'/'+license,'licenses/'+name+'.txt');
  }
  for(const dir of ['pages','images']){
    const valid=new Set(dir==='pages'?items.map(it=>it.id+'.js'):images.map(it=>path.basename(it.src)));
    for(const f of fs.readdirSync(path.join(out,dir)))
      if(/^[a-f0-9]{14}\.(js|svg)$/.test(f)&&!valid.has(f))fs.unlinkSync(path.join(out,dir,f));
  }
  console.log('专题',topics.length,'长文',items.filter(i=>i.group!=='terms').length,'词卡',items.filter(i=>i.group==='terms').length,'配图',images.length,counts);
}
build();
if(process.argv.includes('--dev')){
  const mime={'.html':'text/html','.js':'text/javascript','.css':'text/css','.svg':'image/svg+xml','.woff2':'font/woff2'};
  let version=Date.now(),timer;
  const send=(res,status,body)=>{res.writeHead(status);res.end(body)};
  http.createServer((req,res)=>{
    res.setHeader('Cache-Control','no-cache');
    if(req.url==='/__version')return send(res,200,String(version));
    const url=req.url.split('?')[0],file=path.resolve(out,'.'+(url.endsWith('/')?url+'index.html':url));
    if(!file.startsWith(out+path.sep)||!fs.statSync(file,{throwIfNoEntry:false})?.isFile()||fs.realpathSync(file)!==file)return send(res,404,'Not found');
    res.setHeader('Content-Type',mime[path.extname(file)]||'text/plain');
    if(file.endsWith('/index.html'))return send(res,200,read(file).replace('<body>','<body data-dev="'+version+'">'));
    fs.createReadStream(file).pipe(res);
  }).listen(Number(process.env.PORT||4173),'127.0.0.1',()=>console.log('http://127.0.0.1:'+(process.env.PORT||4173)));
  const update=()=>{clearTimeout(timer);timer=setTimeout(()=>{try{build();version=Date.now()}catch(e){console.error(e)}},350)};
  fs.watch(here,(_,f)=>{if(['index.html','app.js','ui.css','prints.js','mark.svg'].includes(f))update()});
  const watchers=new Map();
  function syncFolders(){
    const folders=new Set(list('').filter(f=>f.isDirectory()&&/^(\d+-|关键词库)/.test(f.name)).map(f=>f.name));
    for(const [name,watcher] of watchers)if(!folders.has(name)){watcher.close();watchers.delete(name)}
    for(const name of folders)if(!watchers.has(name)){
      watchers.set(name,fs.watch(path.join(source,name),{recursive:true},(event,n)=>{if(event==='rename'||/\.(md|svg)$/.test(n))update()}));
    }
  }
  syncFolders();
  fs.watch(source,(_,f)=>{if(/^(\d+-|关键词库)/.test(f)){syncFolders();update()}});
}
