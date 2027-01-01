// All plates are drawn from geometry, without external image requests.
const Prints=(()=>{
const sea='#546980', navy='#26394f', gray='#a8acb1', pale='#cdc9c0', red='#a13940', rust='#87353c', peach='#d6a393';
const {sin,cos,exp,abs,sqrt,PI}=Math;
function tools(canvas,w,h){
  const c=canvas.getContext('2d');
  canvas.width=w*2;canvas.height=h*2;c.scale(2,2);
  let seed=301;
  function rand(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed/4294967296}
  function dot(x,y,r,col,a=1){
    if(r<=0)return;
    c.globalAlpha=a;c.fillStyle=col;c.beginPath();c.arc(x,y,r,0,PI*2);c.fill()
  }
  function line(points,col,width=1,a=1){
    c.globalAlpha=a;c.beginPath();c.strokeStyle=col;c.lineWidth=width;
    for(const p of points)c.lineTo(...p);
    c.stroke()
  }
  return {c,rand,dot,line}
}
function coast(el){
  const {c,dot,line,rand}=tools(el,800,380);
  // A screen-printed shoreline with layers of breaking waves.
  for(let j=0;j<150;j++){
    let y=219+j*1.22;
    for(let i=0;i<110;i++){
      let x=rand()*800;
      const roll=4*sin(x/51+j/16)+1.9*sin(x/15+j/5);
      const near=y>342-0.065*x+7*sin(x/80)+rand()*9;
      const color=near?[rust,red,red,'#bb5150',peach]:[sea,'#7e8fa5',navy,'#a1acb9',peach];
      const yy=y+roll*(j/150+.03), len=rand()*(4+j*.13);
      const a=Math.min(1,(x/610)**1.7)*(.13+rand()*.64)*(near?1:.7);
      line([[x,yy],[x+len,yy+rand()*1.6-.8]],color[Math.floor(rand()*5)],rand()*1.85+.4,a)
    }
  }
  for(let x=0;x<800;x+=3.6)for(let y=220;y<382;y+=3.6){
    const near=y>343-x*.065+7*sin(x/80);
    dot(x,y,.34+rand()*1.29,near?rust:sea,Math.min(.57,x/1050)*rand())
  }
  // Print a helix on a slant. Depth controls both dot size and overprinting.
  c.save();c.translate(459,183);c.rotate(-.347);
  const angle=x=>x/66+.64;
  function strand(x,side,y=0){
    const t=angle(x)+side*PI;
    return [x+7*sin(t),sin(t)*(93+y)+9*cos(x/113)]
  }
  for(let x=-450;x<480;x+=13){
    const a=strand(x,0),b=strand(x,1);
    const n=Math.round(abs(a[1]-b[1])/3);
    for(let j=0;j<n;j++){
      const f=j/n;
      dot(a[0]+f*(b[0]-a[0]),a[1]+f*(b[1]-a[1]),1.28,j<n*.5?sea:rust,.78);
    }
  }
  for(let front of [false,true])for(let side=0;side<=1;side++){
    for(let x=-470;x<=470;x+=3.2){
      const t=angle(x)+side*PI,z=cos(t);
      if((z>=0)!==front)continue;
      const cx=x+7*sin(t),cy=93*sin(t)+9*cos(x/113);
      const tilt=Math.atan(93*cos(t)/66);
      for(let j=-5;j<=5;j++){
        const d=j*(3.2+.33*z);
        const fade=(1-(j/6)**2);
        const col=side?(j===-4?peach:(j>1?rust:red)):(j<-3?gray:(j>0?navy:sea));
        dot(cx-sin(tilt)*d,cy+cos(tilt)*d,(1.2+fade*.78+z*.25)*(1+.14*rand()),col,.84+z*.14)
      }
    }
  }
  c.restore();
  for(const [x,y,s,r] of [[237,94,.82,-.18],[275,72,1,-.27],[305,98,.57,.1],[681,184,.7,-.2],[704,170,.48,.19]]){
    c.save();c.translate(x,y);c.rotate(r);c.scale(s,s);
    c.fillStyle=navy;c.globalAlpha=.79;
    c.fill(new Path2D('M-13 -4Q-5 -5 0 1Q6 -5 14 -3Q6 -3 0 4Q-6 -3 -13 -4'));c.restore()
  }
  for(let k=0;k<34000;k++)dot(rand()*800,rand()*380,rand()*.68,rand()<.6?navy:'#fff',.1);
}
function plate(el,id){
  const {c,line,dot,rand}=tools(el,200,160);
  const palette=[sea,red,navy,peach], inks=[red,sea];
  const seq=(n,f)=>Array.from({length:n},(_,i)=>f(i));
  const jitter=()=>rand()+rand()+rand()-1.5;
  const two=()=>rand()>.5?sea:red;
  switch(+id){
  case 0:
    for(let k=2;k>=0;k--){
      const pt=(i,j)=>[100+(i-j)*4.7,8+(i+j)*2.15+37*k],col=[sea,red,navy][k];
      for(let i=0;i<=15;i++){
        line([pt(i,0),pt(i,15)],col,.52,.68);line([pt(0,i),pt(15,i)],col,.52,.68);
        for(let j=0;j<=15;j++)dot(...pt(i,j),.95+k*.03,col,.85)
      }
      if(k>0)for(let [i,j] of [[0,15],[15,0],[15,15]]){let p=pt(i,j);for(let y=1;y<10;y++)dot(p[0],p[1]-3.6*y,.54,navy,.62)}
    }break;
  case 1:
    for(let y=0;y<4;y++)line([[15,120-25*y],[185,120-25*y]],gray,.55,.55);
    for(let i=0;i<9;i++){
      const b=[0,2,1,3,0,1,2,3,1][i],x=25+i*18.5;
      c.font='bold 10px monospace';c.textAlign='center';c.fillStyle=palette[b];c.globalAlpha=1;c.fillText('ACTG'[b],x,139)
    }
    for(let b=0;b<4;b++){
      const pts=seq(340,i=>{
        const x=15+i/2;let y=119-jitter()*2;
        for(let j=0;j<9;j++){
          const peak=[0,2,1,3,0,1,2,3,1][j];
          y-=exp(-(((x-25-18.5*j+b*.5)/6.7)**2))*(peak===b?[35,61,96,55,85,73,98,58,44][j]:rand()*4)
        }return [x,y]
      });
      line(pts,palette[b],1.8);
      pts.forEach(([x,y],i)=>{if(i%5===0)for(let v=y;v<119;v+=3.5) dot(x,v,.66,palette[b],.65)})
    }break;
  case 2:
    for(let j=0;j<20;j++)for(let i=0;i<26;i++){
      const x=i*6.4+20,y=j*6.4+19, d=Math.hypot(x-76,y-80),e=Math.hypot(x-124,y-80);
      if(Math.min(d,e)<57)dot(x,y,3.23-.013*Math.min(d,e),Math.max(d,e)<57?(j>13?rust:navy):j<5?gray:j>13?red:sea)
    }break;
  case 3:
    for(let i=0;i<1100;i++){
      const x=rand()*167, peak=90*exp(-(((x-87)/9)**2))+53*exp(-(((x-23)/7)**2))+46*exp(-(((x-126)/8)**2));
      let y=131-(peak+rand()*17)*(rand()**.42)-rand()*18;
      dot(16+x,y,1.25,y<66?red:[sea,gray,navy][Math.floor(x/18)%3],.86)
    }
    c.setLineDash([3,3]);line([[12,66],[187,66]],red,.85);break;
  case 4:
    for(let i=0;i<16;i++)for(let j=0;j<13;j++){
      const v=sin((i+j)*.45)+jitter();c.fillStyle=v>0?red:sea;c.globalAlpha=.12+Math.min(.84,abs(v)*.55);c.fillRect(49+i*8,27+j*8,7.1,7.1)
    }
    for(let i=0;i<6;i++){let y=31+16*i;line([[47,y],[33,y],[33,y+8],[47,y+8]],navy,.8);line([[33,y+4],[24,y+4],[24,115]],navy,.7)}break;
  case 5:
    for(let j=0;j<16;j++){
      const pts=seq(105,i=>[18+i*1.55,129-99*exp(-(((i-34-j*2)/19)**2))]);
      line(pts,j<8?red:sea,1.23,.9)
    }break;
  case 6:
    for(let j=0;j<10;j++)for(let i=0;i<17;i++){
      let a=(i===5||i===12)&&rand()<.5?'–':'ACTG'[(i*5+Math.round(rand()**6))%4];
      c.fillStyle=(i===5||i===12||i===9)?red:sea;c.font='bold 10px monospace';c.textAlign='center';c.fillText(a,24+i*9.5,28+j*12)
    }break;
  case 7:{
    const pts=seq(56,i=>[100+145*jitter()/2,77+98*jitter()/2]);
    for(let [x,y] of pts)for(let [a,b] of pts)if(Math.hypot(x-a,y-b)<35)line([[x,y],[a,b]],sea,.65,.44);
    for(let [x,y] of pts)dot(x,y,rand()*3.8+1,two());break;
  }
  case 8:
    for(let j=0;j<9;j++)line(seq(320,i=>{
      const t=i*PI/159.5;return [100+52*cos(2*t)+19*cos(7*t)+j*sin(t),79+45*sin(3*t)+11*sin(t*8)+j*cos(t)]
    }),j>4?red:sea,1.4,.9);break;
  case 9:
    for(let i=0;i<45;i++){
      const x=94+rand()*137-62,y=26+rand()*108;
      c.save();c.translate(x,y);c.rotate(rand()*6);c.beginPath();c.roundRect(-10,-3.5,20,7,4);c.fillStyle=two();c.globalAlpha=rand()*.65+.35;c.fill();c.restore()
    }break;
  case 11:
    for(let j=0;j<12;j++){
      const x=22+14*j;
      dot(x,130,4.2,j%4===1?red:navy);
      for(let k=j+1;k<12;k++){
        const d=(k-j)*14;
        if(rand()<.35)continue;
        line(seq(61,i=>[x+d*(1-cos(i*PI/60))/2,122-(d*.64+5)*sin(i*PI/60)]),j%4===1?red:sea,j%4===1?1.55:1,.73)
      }
    }
    break;
  case 12: {
    const paths=[
      [[16,80],[49,80],[83,38],[117,38],[151,80],[184,80]],
      [[49,80],[83,80],[117,80],[151,80]],
      [[49,80],[83,122],[117,122],[151,80]]
    ];
    for(const [k,path] of paths.entries()){
      const color=[sea,navy,red][k];
      for(let j=1;j<path.length;j++){
        const [x,y]=path[j-1],[u,v]=path[j];
        line(seq(33,i=>[x+(u-x)*i/32,y+(v-y)*(1-cos(PI*i/32))/2]),color,2.4,.86)
      }
    }
    for(const [k,path] of paths.entries())for(const [x,y] of path){
      dot(x,y,7,y===80?navy:k===2?red:sea);dot(x,y,2.6,'#fff')
    }
    break;
  }
  case 13:
    for(let j=1;j<=17;j++){
      const n=j*6;
      for(let i=0;i<n;i++){
        const t=2*PI*i/n,x=j*2.8*cos(t)*(1+.19*sin(t)),y=j*3.7*sin(t);
        const yolk=x*x+(y-12)**2<540;
        dot(100+x,80+y,yolk?1.65:1.25,yolk?red:j>14?navy:sea,(yolk||j>14) ? .94 : .54)
      }
    }
    break;
  case 14:
    // Triangular contact map, with nested domains along the diagonal.
    for(let i=0;i<39;i++)for(let j=i;j<39;j++){
      const x=16+(i+j)*2.2,y=121-(j-i)*2.2;
      const near=(i>>3)===(j>>3),mid=(i>>4)===(j>>4);
      dot(x,y,1.48,near?red:mid?rust:sea,(near ? .83 : mid ? .5 : .18)+rand()*.16)
    }
    break;
  case 15:
    for(const dir of [-1,1])for(let i=0;i<63;i++){
      const x=18+2.64*i,peak=[6,19,21,33,44,53].includes(i);
      const h=peak?26+rand()*34:3+rand()**3*24;
      line([[x,80+dir*2],[x,80+dir*h]],dir<0?navy:red,peak?2.4:1.5,peak?1:.67)
    }
    line([[13,80],[187,80]],gray);break;
  case 16: {
    const branch=(x,start,n)=>{
      const y=25+(start+(n-1)/2)*10;
      if(n===1){
        const end=158+rand()*22,col=start<4?red:sea;
        line([[x,y],[end,y]],col,1.7);dot(end,y,3.5,col)
      }else{
        const split=n===12?4:Math.ceil(n/2);
        for(const [s,m] of [[start,split],[start+split,n-split]]){
          const v=25+(s+(m-1)/2)*10,u=x+24+rand()*8;
          line([[x,y],[x,v],[u,v]],s+m<=4?red:navy,1.7);branch(u,s,m)
        }
      }
    };
    branch(22,0,12);break;
  }
  case 17:
    for(let j=0;j<5;j++){
      const y=34+23*j;
      line([[17,y],[183,y]],sea,1.3);
      for(const k of [[0,1,2,3,4],[0,2,3,4],[0,1,4],[0,1,2,4],[0,3,4]][j]){
        c.fillStyle=[navy,sea,red,peach,navy][k];c.fillRect(17+36*k,y-6,22,12)
      }
    }
    break;
  case 18: {
    const ring=seq(8,i=>[100+46*cos(i*PI/4),80+46*sin(i*PI/4)]);
    line([...ring,ring[0]],sea,3);
    ring.forEach(([x,y],i)=>{
      const tip=[100+1.53*(x-100),80+1.45*(y-80)];
      line([[x,y],tip],i%3?sea:red,1.6);
      dot(...tip,4,i%3?sea:red);dot(x,y,8,i%3?navy:red);dot(x,y,3,'#fff')
    });break;
  }
  case 19:
    for(let j=0;j<2;j++)for(let i=0;i<19;i++){
      const x=99+(j?1:-1)*(i<9?8:8+(i-8)*4.3),y=135-i*5.8;
      dot(x,y,3.4,i>14?red:navy);
      if(i>=9)dot(x+(j?1:-1)*12,y+8,3.3,i>14?red:sea)
    }
    break;
  case 20:
    for(let i=0;i<12;i++)for(let j=0;j<8;j++){
      const intensity=rand(),hot=intensity>.8;
      dot(23+14*i,31+14*j,5.6,hot?red:sea,hot?intensity:.16+intensity*.86)
    }
    break;
  case 21:
    for(let i=0;i<82;i++){
      const t=i*2*PI/82,col=i<13||i>61&&i<69?red:sea;
      const pos=(a,r)=>[100+r*cos(a),80+r*sin(a)];
      line([pos(t,55),pos(t,61+rand()*8)],col,3.3);
      if(i%2===0){
        const a=pos(t,51),b=pos(t+1.2+rand()*3.6,51);
        line(seq(41,k=>{
          const u=k/40;
          return a.map((v,j)=>v*(1-u)**2+2*(1-u)*u*(j?80:100)+b[j]*u*u)
        }),col,col===red?1.7:1,col===red ? .75 : .42)
      }
    }
    break;
  case 22: {
    // Strata in a lake core, with gaps in the sediment record.
    for(let j=0;j<29;j++){
      const ridge=(x)=>20+j*4.2+6.2*sin(x/28+j*.042)+2.4*cos(x/12+j*.13);
      const col=j===5||j===6||j===19?red:j>18?navy:j>10?sea:j>6?peach:gray;
      for(let i=0;i<73;i++){
        const x=20+i*2.24+jitter()*.74;
        if(rand()<.062)continue;
        dot(x,ridge(x)+jitter()*1.3,.55+rand()*1.19,col,.54+rand()*.43)
      }
    }
    break
  }
  case 23: {
    // A pair of partially shared sets.
    const centers=[[75,75],[122,86]],r=53;
    for(let j=0;j<23;j++)for(let i=0;i<30;i++){
      const x=15+5.92*i+(j%2)*2.96,y=19+5.52*j;
      const [a,b]=centers.map(([u,v])=>Math.hypot(x-u,y-v)<r);
      if(!a&&!b)continue;
      dot(x,y,a&&b?2.38:1.68,a&&b?red:a?navy:sea,a&&b?.98:.71+rand()*.2)
    }
    centers.forEach(([x,y],j)=>line(seq(91,i=>[x+r*cos(i*PI/45),y+r*sin(i*PI/45)]),j?sea:navy,.8,.62))
    break
  }
  case 24: {
    // Individual trajectories about a common level.
    for(let j=0;j<23;j++){
      const high=j<12, col=high?sea:red;
      const offset=jitter()*10, amp=30+rand()*17,phase=jitter()*.18;
      const point=t=>[20+t*161,80+offset+(high?-1:1)*amp*cos(t*2.35*PI+phase)];
      line(seq(101,i=>point(i/100)),col,j%6===0?1.8:.86,j%6===0?.88:.22);
      if(j%6===0)for(let k=0;k<6;k++)dot(...point(k/5),2.4,col)
    }
    for(let j=0;j<14;j++)line([[19+j*12,80],[26+j*12,80]],navy,1.45,.78)
    break
  }
  case 25: {
    for(let j=0;j<16;j++)line([[86,11+j*8.6],[86,15+j*8.6]],gray,1.25);
    const rows=[[73,41,7],[116,47,5],[126,34,9],[106,25,13],[82,37,8],[132,40,7],[113,19,15]];
    rows.forEach(([x,w,s],j)=>{
      const y=22+15.7*j,col=j%3?navy:sea;
      line([[x-w,y],[x+w,y]],col,1.7,.92);
      c.globalAlpha=.98;c.fillStyle=col;c.fillRect(x-s/2,y-s/2,s,s)
    });
    line([[24,127],[178,127]],gray,.8,.74);
    c.globalAlpha=.97;c.fillStyle=red;c.beginPath();
    for(const p of [[85,140],[109,132],[133,140],[109,148]])c.lineTo(...p);
    c.closePath();c.fill();
    break
  }
  case 26: {
    for(let j=0;j<=6;j++){
      line([[33+j*21,17],[33+j*21,143]],gray,.65,.5);
      line([[33,17+j*21],[159,17+j*21]],gray,.65,.5)
    }
    for(let j=0;j<12;j++)line([[33+j*10.5,143-j*10.5],[39+j*10.5,137-j*10.5]],navy,1.7);
    for(let j=0;j<310;j++){
      const u=rand(),v=.14+.71*u+jitter()*.18;
      dot(33+126*u,143-126*v,.55+rand()*1.23,sea,.5)
    }
    const curve=seq(51,i=>[33+126*i/50,143-126*(.14+.71*i/50)]);
    line(curve,red,2.5);
    for(let j=0;j<6;j++)dot(...curve[10*j],3.8,red);
    break
  }

  default:
    for(let i=0;i<940;i++){
      const k=i%5,x=[55,92,142,117,69][k]+jitter()*35,y=[90,111,65,42,49][k]+jitter()*26;
      dot(x,y,1.5,[red,peach,navy,sea,gray][k],.8)
    }
  }
}
// The coast is deterministic and expensive to redraw on every return to the grid.
let cover;
function draw(root){
  const hero=root.querySelector('[data-coast]');
  if(hero){
    if(!cover){cover=document.createElement('canvas');coast(cover)}
    hero.width=cover.width;hero.height=cover.height;
    hero.getContext('2d').drawImage(cover,0,0)
  }
  root.querySelectorAll('canvas[data-plate]').forEach(el=>plate(el,el.dataset.plate));
}
return {draw}
})();
