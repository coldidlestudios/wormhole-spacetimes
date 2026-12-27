/* Two leaves for assemble.py. The contents ranges follow the compiled lengths. */
#set document(title:"Wave propagation, energy and tides in wormhole spacetimes",date:none)
#set page(paper:"a4",margin:(x:22mm,top:21mm,bottom:20mm))
#set text(font:"Libertinus Serif",size:11.25pt,lang:"en",region:"US",hyphenate:false)
#set par(leading:6.5pt,spacing:8pt,justify:false)
#let top(label) = [
  #text(size:10pt,tracking:0.38pt)[#smallcaps(label)] #h(1fr) #text(size:10pt)[21 December 2026]
  #v(2pt)
  #line(length:100%,stroke:.6pt)
  #v(10pt)
]
#let entry(id,title,note) = block(width:100%,breakable:false,above:23pt,below:1pt)[
  #set par(leading:6.15pt,spacing:4pt)
  #grid(columns:(28pt,1fr,52pt),column-gutter:4pt,row-gutter:8pt,
    [#text(weight:"bold",size:12.3pt)[#id]],
    [#text(weight:"bold",size:12.3pt)[#title]],
    align(right)[#text(size:11pt,number-type:"lining")[#sys.inputs.at(id)]],
    [], [#note], [])
]
#let credit(name,where,body) = block(width:100%,breakable:false,above:15pt,below:0pt)[
  #set par(leading:6.35pt,spacing:4pt)
  #grid(columns:(111pt,1fr),column-gutter:12pt,
    [#text(weight:"bold",size:11.3pt)[#name] \ #text(size:10.2pt)[#where]], [#body])
]
#top[Collected papers in gravitation]
#block[#set par(leading:10pt)
#text(size:23pt,weight:"bold")[Wave propagation, energy and tides \ in wormhole spacetimes]]
#v(7pt)
Four theoretical studies of prescribed wormhole geometries. Each paper gives its own conventions, calculations and references. The ranges below refer to pages in this PDF. Page numbers in the running heads refer to the individual papers.

#v(9pt)
#text(size:10pt,tracking:0.3pt)[#smallcaps[Contents] #h(1fr) #smallcaps[PDF pages]]
#v(-1pt)
#line(length:100%,stroke:.35pt)
#entry("I",[Finite-time transmission and tidal impulses \ in the Damour–Solodukhin wormhole],[
  In the limiting dipole example, a sender who knows the phase can deliver half the energy in 115 round trips after first arrival. A preset pulse with unknown phase can guarantee only 1.018% by then. A separate calculation follows a freely falling pair.
])
#entry("II",[Polar and axial gravitational scattering \ by a massless Ellis–Bronnikov wormhole],[
  At a frequency where the axial reflection vanishes, the polar gravitational wave returns 8.06% of the incident flux. A reflected scalar wave carries an equal negative flux.
])
#entry("III",[Transmission at low frequency and static boundary data \ in two-ended wormhole geometries],[
  For a cut at 50 throat radii, the turning point is almost ten times farther out. Including the tail reduces the transmitted power by about 147 orders of magnitude. A separate calculation gives the field of a static shell.
])
#entry("IV",[Exterior stability, curvature and tidal forces \ in selected wormhole models],[
  A sum of squares gives a nonnegative energy on the isolated exterior of a charged wormhole. Joining it to a throat requires a boundary condition. Other examples concern a curvature singularity and a sign change in the tide.
])
#entry("AI",[Contributions and review history],[
  The final page records each AI system’s work across the collection.
])
#v(1fr)
#line(length:100%,stroke:.35pt)
#v(2pt)
#text(size:10pt)[Research drafts for human review #h(1fr) Four papers]
#pagebreak()

#top[Wormhole spacetimes]
#text(size:20pt,weight:"bold")[Contributions and review history]
#v(8pt)
AI systems contributed to the derivations, programs, figures and writing. Each paper closes with its own contribution statement. The numerals below refer to the four papers in the contents.

#v(5pt)
#credit([OpenAI Codex],[Papers I–IV],[
  Developed the arguments, wrote and ran the calculations, prepared the figures and drafted the papers. The GPT-6 editorial pass revised the exposition and notation, and added proofs and numerical controls.
])
#credit([GPT-6.3 Astra],[Paper IV],[
  Identified the curvature pole at a moving zero of the inverse radial metric and the role of the static term in the transverse tide.
])
#credit([Claude Fable 5.2],[Papers I, II and IV],[
  Distinguished a preset pulse from one adjusted after an echo. Caught a sign error in a draft of II and proposed an independent check at the reflection zero. Checked travel scales in the tidal example.
])
#credit([Gemini Helium],[Papers I, III and IV],[
  Checked the resonance, the falling trajectories and the one-interval root, which exposed an error in an angle. Tested the guarantee for an unknown phase, the sensitivity of transmitted power to the integration limit, the static flux split, the exterior domain and the moving minimum.
])
#credit([Gemini Neon],[Papers I–IV],[
  Checked the input phase, the tidal signs, the barrier calculation, the lapse variation, the cutoff integral and the curvature pole. Proposed revisions to the abstracts and conclusions. The contribution to II was editorial.
])
#credit([Claude Opus 5.6],[Papers I–IV],[
  Recomputed the main results separately, checked the drafts against the cited papers, identified missing credit and prepared this public edition.
])
#v(1fr)
#text(size:10.5pt)[The reviews addressed selected drafts and calculations. Human assessment of the results, attribution and suitability for publication remains outstanding.]
