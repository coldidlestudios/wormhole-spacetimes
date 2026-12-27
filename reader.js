// Short editions share the original equations, slider and scientific figures.
const edition = (() => {
 const languages = {
  en:'English', 'zh-Hans':'简体中文', fr:'Français', de:'Deutsch', it:'Italiano',
  ja:'日本語', ko:'한국어', pl:'Polski', 'pt-BR':'Português (Brasil)', ru:'Русский',
  es:'Español', uk:'Українська', tlh:'tlhIngan Hol'
 };
 const main=document.querySelector('main'), dialog=document.querySelector('dialog');
 const url=new URL(location.href), requested=url.searchParams.get('lang');
 const valid=k=>Object.hasOwn(languages,k)&&(k==='en'||windowHasTranslation(k));
 function windowHasTranslation(k){return typeof editions!=='undefined' && Object.hasOwn(editions,k)}
 const pref='wormhole.language.v1';
 let saved;
 try{saved=localStorage.getItem(pref)}catch{}
 const lang=valid(requested)?requested:valid(saved)?saved:'en';
 const locale=lang==='tlh'?'en':lang;
 const switcher=document.querySelector('#switch');
 switcher.hidden=false;
 switcher.textContent=languages[lang]+'  ▾';
 switcher.onclick=()=>dialog.showModal();
 for(const [code,label] of Object.entries(languages)){
  if(!valid(code)) continue;
  const a=document.createElement('a'),dest=new URL(url);
  dest.searchParams.set('lang',code);
  a.href=dest.href;a.hreflang=code;a.lang=code;a.textContent=label;
  if(code==='tlh')a.append(' · Klingon');
  if(code===lang&&(valid(saved)||valid(requested)))a.setAttribute('aria-current','true');
  a.onclick=e=>{
   if(e.metaKey||e.altKey||e.ctrlKey||e.shiftKey)return;
   try{localStorage.setItem(pref,code)}catch{}
   if(code===lang){e.preventDefault();history.replaceState(null,'',dest.href);dialog.close();switcher.focus()}
  };
  dialog.querySelector('nav').append(a);
 }
 const show=!valid(requested)&&!valid(saved);
 if(show)dialog.showModal();
 if(lang==='en')return {locale};
 document.documentElement.lang=lang;
 const t=editions[lang], labels=t[5].split('|'),table=t[11].split('|'),links=t[28].split('|');
 document.title=t[0];document.querySelector('meta[name=description]').content=t[1];
 const panel=document.querySelector('#lab'), grid=document.querySelector('.scroll');
 const figures=Array.from(main.querySelectorAll(':scope > figure'));
 const refs=Array.from(main.querySelectorAll('a'));
 main.replaceChildren();
 const add=(tag,text)=>{const el=document.createElement(tag);el.textContent=text;main.append(el);return el};
 const paragraph=i=>add('p',t[i]), heading=i=>add('h2',t[i]);
 const paper=(index,n,i)=>{const a=refs[index];a.textContent=n+' · '+t[i]+' (PDF, EN)';add('p','').append(a)};
 const figure=(index,i)=>{
  const f=figures[index]; f.querySelector('figcaption').textContent=t[i];
  f.querySelector('img').alt='';main.append(f)
 };
 add('h1',t[0]);paragraph(1);add('div',t[2]).className='note';
 heading(3);paragraph(4);
 panel.querySelector('label span').textContent=labels[0];
 panel.querySelectorAll('.read span').forEach((e,i)=>e.textContent=labels[i+2]);
 panel.querySelector('#labnote').textContent=t[6];
 panel.querySelector('#plot').setAttribute('aria-label',t[7]);
 main.append(panel);paragraph(7);paper(0,'I',8);
 heading(9);paragraph(10);
 grid.querySelectorAll('th,td').forEach((e,i)=>e.textContent=[table[0],table[1],'300 km','≈ 4 km/s',table[2],'≈ 8 cm/s'][i]);
 main.append(grid);paragraph(12);figure(0,13);paper(1,'I',8);
 heading(14);paragraph(15);figure(1,16);paper(2,'II',17);
 heading(18);paragraph(19);figure(2,20);paragraph(21);paper(3,'III',22);
 heading(23);paragraph(24);paper(4,'IV',25);
 heading(26);paragraph(27);add('h2',links[0]);
 for(let i=1;i<4;i++){const a=refs[i+4];a.textContent=links[i]+(i===1?' (PDF, EN)':' (EN)');add('p','').append(a)}
 add('footer',t[29]);
 return {locale,axis:labels[1]};
})();
