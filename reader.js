// Short editions share the original equations, slider and scientific figures.
const edition = (() => {
 const languages = {
  en:'English', ar:'العربية', 'zh-Hans':'简体中文', fr:'Français', de:'Deutsch', hi:'हिन्दी', id:'Bahasa Indonesia', it:'Italiano',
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
 const locale=lang==='tlh'?'en':lang==='ar'?'ar-u-nu-arab':lang;
 const switcher=document.querySelector('#switch');
 const picker={
  ar:['اختر لغتك','إغلاق'], hi:['अपनी भाषा चुनें','बंद करें'], id:['Pilih bahasa','Tutup'],
  en:['Choose your language','Close'], 'zh-Hans':['选择语言','关闭'],
  de:['Sprache wählen','Schließen'], fr:['Choisissez votre langue','Fermer'],
  it:['Scegli la lingua','Chiudi'], ja:['言語を選択','閉じる'], ko:['언어 선택','닫기'],
  pl:['Wybierz język','Zamknij'], 'pt-BR':['Escolha o idioma','Fechar'],
  ru:['Выберите язык','Закрыть'], es:['Elige tu idioma','Cerrar'],
  uk:['Виберіть мову','Закрити'], tlh:['Hol yIwIv','yISoQmoH']
 };
 const [title,close]=picker[lang];
 document.documentElement.dir=lang==='ar'?'rtl':'ltr';
 dialog.lang=lang;
 document.querySelector('#choose').textContent=title;
 const dismiss=document.querySelector('#close');
 dismiss.setAttribute('aria-label',close);
 dismiss.onclick=()=>dialog.close();
 dialog.onclick=e=>{
  const b=dialog.getBoundingClientRect();
  if(e.target===dialog && (e.clientX<b.left||e.clientX>b.right||e.clientY<b.top||e.clientY>b.bottom))dialog.close();
 };
 dialog.addEventListener('close',()=>switcher.focus({preventScroll:true}));
 switcher.hidden=false;
 switcher.textContent=languages[lang]+'  ▾';
 switcher.onclick=()=>dialog.showModal();
 for(const [code,label] of Object.entries(languages)){
  if(!valid(code)) continue;
  const a=document.createElement('a'),dest=new URL(url);
  dest.searchParams.set('lang',code);
  a.href=dest.href;a.hreflang=code;a.lang=code;a.dir='auto';a.textContent=label;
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
 // Technical glosses keep numerical claims explicit in the playful edition.
 const gloss={
  4:'At resonance the echoes reinforce each other. A short click delivers 0.04% on the first pass and roughly 1% after all echoes.',
  7:'With known phase, 115 round trips deliver half the energy. Without it, even the best fixed pulse guarantees only about 1%. Listening to one clear echo first nearly closes the gap.',
  10:'Imagine falling feet first, arms outstretched. The pull squeezes you along the fall and stretches you across it. A stronger peak acts for less time, leaving a finite impulse.',
  12:'For a 15 million km throat, the peak lateral acceleration difference across 2 m is about 1 g. Light takes about 19 minutes to cross.',
  15:'At the same frequency the axial wave passes freely. The polar wave reflects about 8% of the incident power. The supporting field carries negative energy and contributes −8% to the reflected balance.',
  19:'Halving the frequency leaves 1/64 of the transmitted power in the simplest radio mode and 1/1024 in one gravitational family. In one example, stopping at 50 throat radii overestimates transmission by a factor of about 10¹⁴⁷.',
  21:'Changing the distant boundary conditions changes the static gravitational effect on the other side by a factor of about 30 in this example.',
  24:'The proof covers only certain disturbances outside one magnetic mouth. At a moving throat one geometry develops infinite curvature while a different one evolves smoothly.',
  27:'Formation and survival remain open. We have not established novelty. If our numbers differ from the literature, treat ours as unchecked.'
 };
 const paragraph=i=>{
  add('p',t[i]);
  if(lang==='tlh'&&gloss[i])add('p',gloss[i]).lang='en';
 };
 const heading=i=>add('h2',t[i]);
 const paper=(index,n,i)=>{const a=refs[index];a.textContent=n+' · '+t[i]+' (PDF, EN)';add('p','').append(a)};
 const figure=(index,i)=>{
  const f=figures[index]; f.querySelector('figcaption').textContent=t[i];
  const img=f.querySelector('img');
  // Keep the detailed source description available, with its actual language.
  img.lang='en';
  if(lang==='tlh'){
   const note=document.createElement('span');note.lang='en';
   note.textContent=' '+['At the throat the transverse separation nearly doubles, while the longitudinal separation falls to about three quarters.','At the marked frequency the axial reflection is zero and the polar reflection is about 0.081.','Log transmission varies with cutoff distance. The small ripple beyond 494 radii is visible on this logarithmic scale.'][index];
   f.querySelector('figcaption').append(note);
  }
  main.append(f)
 };
 add('h1',t[0]);paragraph(1);const disclaimer=add('div',t[2]);disclaimer.className='note';
 heading(3);paragraph(4);
 panel.querySelector('label span').textContent=labels[0];
 panel.querySelectorAll('.read span').forEach((e,i)=>e.textContent=labels[i+2]);
 panel.querySelector('#labnote').textContent=t[6];
 panel.querySelector('#plot').setAttribute('aria-label',t[7]);
 main.append(panel);paragraph(7);paper(0,'I',8);
 heading(9);paragraph(10);
 const units={
  ar:['٣٠٠ كم','نحو ٤ كم/ث','نحو ٨ سم/ث'],
  hi:['300 किमी','लगभग 4 किमी/सेकंड','लगभग 8 सेमी/सेकंड'],
  id:['300 km','≈ 4 km/detik','≈ 8 cm/detik']
 };
 const [radius,fast,slow]=units[lang]||['300 km','≈ 4 km/s','≈ 8 cm/s'];
 grid.querySelectorAll('th,td').forEach((e,i)=>e.textContent=[table[0],table[1],radius,fast,table[2],slow][i]);
 main.append(grid);paragraph(12);figure(0,13);paper(1,'I',8);
 heading(14);paragraph(15);figure(1,16);paper(2,'II',17);
 heading(18);paragraph(19);figure(2,20);paragraph(21);paper(3,'III',22);
 heading(23);paragraph(24);paper(4,'IV',25);
 heading(26);paragraph(27);add('h2',links[0]);
 for(let i=1;i<4;i++){const a=refs[i+4];a.textContent=links[i]+(i===1?' (PDF, EN)':' (EN)');add('p','').append(a)}
 const footer=add('footer',t[29]);
 if(lang==='tlh'){disclaimer.lang='en';footer.lang='en'}
 return {locale,axis:labels[1]};
})();
