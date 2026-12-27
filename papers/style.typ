// Common physics preprint style. The papers use the symbols of their own section.
#let roman(n)=numbering("I",n)
#let citelink(n)=link(label("ref-"+str(n)),str(n))
#let c(..ids) = box[\[#ids.pos().map(citelink).join([, ])\]]
#let refitem(n,body) = block(above:4.8pt,below:0pt,breakable:false)[
  #set text(size:9.2pt)
  #set par(leading:3.2pt,justify:false,first-line-indent:0pt)
  #grid(columns:(20pt,1fr),[\[#n\]],[#metadata(n) #label("ref-"+str(n))#body])
]
#let ax(id) = link("https://arxiv.org/abs/"+id,[arXiv:#id])
#let pgl(id,p,body)=link("https://arxiv.org/pdf/"+id+"#page="+str(p),body)
#let doi(id)=link("https://doi.org/"+id,[doi:#id])
#let plain(body)={set math.equation(numbering:none);body}
#let section(body) = heading(level:1,numbering:none,outlined:true,body)
#let fig(path,alt,cap,wide:false,move:true) = figure(
  image(path,width:100%,alt:alt),kind:image,caption:cap,
  scope:if wide {"parent"} else {"column"},placement:if move {auto} else {none})
#let tab(caption,cols,head,..data) = figure(
  kind:table,caption:caption,placement:none,
  table(columns:cols,align:(x,y)=>if x==0 {left+horizon} else {center+horizon},
    stroke:none,inset:(x:2.3pt,y:2.45pt),table.hline(stroke:0.7pt),table.header(..head),
    table.hline(stroke:0.4pt),..data.pos(),table.hline(stroke:0.7pt)))
#let closematter(info,balance:false) = [
  #section[Data availability]
  #info
  #if balance {colbreak()}
  #section[References]
]
#let contributions(..notes) = [
  #section[AI contributions]
  #set par(leading:3.4pt,justify:false,first-line-indent:0pt)
  #set text(size:9.45pt)
  #for item in notes.pos() {
    block(above:6.4pt,below:1.2pt,breakable:false,item)
  }
  #block(above:6pt,breakable:false)[#emph[This research draft awaits human review.]]
]
#let preprint(title:none,short:none,summary:none,lead:4.15pt,body) = {
  set document(title:title.replace(" | "," "),description:"Research preprint for review. "+short,
    date:none,keywords:("general relativity","wormholes","theoretical physics"))
  set text(font:"Libertinus Serif",size:10.45pt,lang:"en",region:"US",hyphenate:true,
    kerning:true,ligatures:true)
  set page(paper:"a4",margin:(x:16.8mm,top:18mm,bottom:17mm),
    header-ascent:32%,header:context {
      set text(size:9.2pt)
      if counter(page).get().first()>1 {
        [#smallcaps(short) #h(1fr) #counter(page).display("1")]
      }
    })
  set par(justify:true,leading:lead,spacing:lead,first-line-indent:1.16em)
  set math.equation(numbering:"(1)",supplement:[Eq.])
  show math.equation.where(block:true): set block(above:7.2pt,below:7.2pt)
  show math.equation: set text(size:10.35pt)
  set heading(numbering:"I.A.")
  show heading.where(level:1): it => block(width:100%,above:15pt,below:8pt,sticky:true)[
    #set par(leading:3pt,justify:false,first-line-indent:0pt)
    #set text(hyphenate:false)
    #align(center)[#text(size:10.5pt,weight:"bold",tracking:0.25pt)[#if it.numbering!=none {context counter(heading).display("I.") ; h(0.55em)}#smallcaps(it.body)]]
  ]
  show heading.where(level:2): it => block(width:100%,above:11.2pt,below:6pt,sticky:true)[
    #set par(leading:3pt,justify:false,first-line-indent:0pt)
    #set text(hyphenate:false)
    #align(center)[#text(size:10.35pt,weight:"bold")[#context numbering("A.",counter(heading).get().last()) #h(0.32em) #it.body]]
  ]
  set figure(gap:5pt)
  show figure: set block(above:12pt,below:12pt)
  show figure.where(kind:table): set figure(numbering:"I",supplement:[Table])
  show figure.where(kind:image): set figure(supplement:[Fig.])
  show figure.where(kind:table): set figure.caption(position:top)
  show figure: set text(size:9.35pt)
  show figure: set par(leading:3pt,first-line-indent:0pt)
  show table.cell: set text(size:9.45pt)
  set figure.caption(separator:[. #h(.25em)])
  show figure.caption: it=>block(width:100%)[#align(left)[#it]]
  show figure.caption: set par(leading:3.15pt,first-line-indent:0pt,justify:true)
  show ref: it => {
    if it.element != none and it.element.func()==math.equation {
      link(it.target,[Eq.~(#counter(math.equation).at(it.target).first())])
    } else {it}
  }
  align(center,block(width:98%)[
    #set par(justify:false,leading:4.4pt)
    #text(size:16.6pt,weight:"bold",hyphenate:false,title.split(" | ").join(linebreak()))
    #v(6pt)
    #text(size:9.4pt)[Research draft for review]
  ])
  v(8pt)
  align(center,block(width:88%)[
    #set text(size:10.15pt)
    #set par(leading:3.6pt,first-line-indent:0pt,justify:true)
    #align(left)[#summary]
  ])
  v(10pt)
  columns(2,gutter:6.8mm,body)
}
