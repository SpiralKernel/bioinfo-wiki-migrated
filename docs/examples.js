'use strict';
// All input is local. The printed example in the article remains independently readable.
const FieldExamples=(()=>{
 const pct=n=>(n*100).toFixed(1)+'%';
 const signed=n=>(n>0?'+':'')+Number(n.toFixed(2));
 function tail(N){
   // P(X >= 4) for 20 draws without replacement from N items with 20 hits.
   let p=1;
   for(let j=0;j<20;j++)p*=(N-20-j)/(N-j);
   let total=0;
   for(let k=1;k<=20;k++){
     p*=(21-k)**2/(k*(N-40+k));
     if(k>=4)total+=p;
   }
   return total;
 }
 const specs={
  background:['候选不变，扩大背景','20 个候选里有 4 个命中。新增基因都不属于甲类，甲类总数始终是 20。','背景基因数','个',100,1000,50,100,n=>{
   let expected=400/n;
   return [[['预期命中',+expected.toFixed(2),expected/4],['实际命中',4,1]],'富集 '+n/100+' 倍','单侧原始 P 值约为 '+Number(tail(n).toPrecision(5))+'。如果新增基因根本不能入选，较小的 P 值来自不合适的背景。']
  }],
  missing:['如果失访的两只羊也有记录','四只羊首月平均 30 千克。次月只称了两只，各为 40 千克。拖动滑块，给另外两只设一个假想均值。','失访两只的平均体重','千克',10,30,1,20,n=>{
   const m=(40+n)/2;
   return [[['首月全群','30 kg',30/40],['次月推算',m+' kg',m/40]],'平均变化 '+signed(m-30)+' 千克','次月全群均值为 (40 × 2 + '+n+' × 2) ÷ 4 = '+m+' 千克。失访者的真实体重仍然未知。']
  }],
  forest:['哪项研究对合并结果影响更大？','假设两项研究独立且估计同一效应。甲的差值为 6 克，标准误为 2.5 克。乙的差值固定为 2 克。','乙的标准误','克',.5,3,.1,.5,n=>{
   const w=n*n/(6.25+n*n),m=2+4*w,e=1.96/Math.sqrt(.16+1/n**2);
   return [[['甲的权重',pct(w),w],['乙的权重',pct(1-w),1-w]],'合并差值 '+m.toFixed(2)+' 克','正态近似 95% 置信区间为 '+(m-e).toFixed(2)+' 至 '+(m+e).toFixed(2)+' 克。两项标准误相等时，各占一半权重。']
  }],
  alarm:['报警的树里有多少真异常？','每园 200 棵树。假设灵敏度固定为 80%，特异度固定为 90%，只改变异常树的比例。','异常率','%',5,50,5,5,n=>{
   const a=2*n*.8,b=(200-2*n)*.1;
   return [[['正确预警',a+' 棵',a/(a+b)],['误报',b+' 棵',b/(a+b)]],'精确率 '+pct(a/(a+b)),'分母是全部 '+(a+b)+' 次预警。另有 '+(2*n-a)+' 棵异常树没有触发预警。']
  }],
  detection:['没看到鸟，湖里就没有吗？','假设 40% 的湖有鸟。在场时每次看到的机会是 50%，各次观察条件独立，状态不变且没有误报。','观察次数','次',1,6,1,3,n=>{
   const p=.5**n,m=320*p,q=m/(480+m);
   return [[['有鸟却全漏¹',pct(p),p],['没看到时有鸟²',pct(q),q]],'仍有鸟的概率 '+pct(q),'¹ 在有鸟的 320 座湖中，预计有 '+m+' 座从未见鸟。² 加上真正无鸟的 480 座，没看到鸟的共 '+(480+m)+' 座。']
  }]
 };
 function mount(key,root,href){
  if(!Object.hasOwn(specs,key))return;
  const [title,context,label,unit,min,max,step,init,calc]=specs[key];
  const el=document.createElement('section');
  el.id='try';el.className='field-case';el.setAttribute('aria-labelledby','case-title');
  el.innerHTML=`<div class="case-head"><a href="#examples">互动例题</a><button type="button">重置</button></div>
    <div id="case-title">${title}</div><p>${context}</p>
    <label for="case-in">${label}<b></b></label>
    <input id="case-in" type="range" min="${min}" max="${max}" step="${step}" value="${init}">
    <div class="limits"><span>${min}${unit}</span><span>${max}${unit}</span></div>
    <div class="case-output" aria-live="polite" aria-atomic="true"></div>
    <a href="${href}">从头读这篇文章 ↑</a>`;
  const input=el.querySelector('input');
  function show(){
    const n=input.valueAsNumber,[bars,result,note]=calc(n);
    el.querySelector('label b').textContent=n+unit;
    input.setAttribute('aria-valuetext',n+unit);
    el.querySelector('.case-output').innerHTML=bars.map(([name,val,w])=>`<div class="case-row"><span>${name}</span><i aria-hidden="true"><u style="width:${w*100}%"></u></i><b>${val}</b></div>`).join('')+`<strong>${result}</strong><p>${note}</p>`;
  }
  input.oninput=show;
  el.querySelector('button').onclick=()=>{input.value=init;show()};
  show();
  const anchor=root.querySelector('figure:last-of-type')||root.querySelector('.study-note');
  if(anchor)anchor.after(el);else root.append(el)
 }
 return {mount}
})();
