"""Assemble the four individual PDFs with dynamic contents and internal links.

This optional step uses PyMuPDF. The four articles remain separate Typst sources.
"""
import argparse
from pathlib import Path
import re
import sys
import pymupdf as pdf
import typst
from reproduce import ARTICLES, HERE

TITLE = "Wave propagation, energy and tides in wormhole spacetimes"
BOOK = "Wormhole-spacetimes.pdf"
END = "Contributions and review history"
NAMES = {
    "OpenAI Codex": {"I", "II", "III", "IV"},
    "GPT-6.3 Astra": {"IV"},
    "Claude Fable 5.2": {"I", "II", "IV"},
    "Gemini Helium": {"I", "III", "IV"},
    "Gemini Neon": {"I", "II", "III", "IV"},
    "Claude Opus 5.6": {"I", "II", "III", "IV"},
}


def signature(link, shift=0):
    box = tuple(round(t, 2) for t in link["from"])
    if link["kind"] == pdf.LINK_URI:
        uri = link["uri"]
        assert uri.startswith("https://"), uri
        return box, uri
    if link["kind"] == pdf.LINK_GOTO:
        return box, shift + link["page"], tuple(round(t, 2) for t in link["to"])
    raise ValueError(link)


def info(articles):
    paths = {i: articles/(stem+".pdf") for i, stem in ARTICLES.items()}
    starts, spans, cursor = {}, {}, 1
    for i, path in paths.items():
        with pdf.open(path) as p:
            starts[i] = cursor
            spans[i] = f"{cursor+1}–{cursor+len(p)}"
            cursor += len(p)
    starts["AI"], spans["AI"] = cursor, str(cursor+1)
    return paths, starts, spans


def check(data, paths, starts, spans):
    with pdf.open(stream=data, filetype="pdf") as joined:
        assert len(joined) == starts["AI"]+1
        assert joined.metadata["title"] == TITLE
        assert len(joined[0].get_links()) == len(starts)
        assert sorted(l["page"] for l in joined[0].get_links()) == list(starts.values())
        cover = joined[0].get_text().splitlines()
        for span in spans.values():
            assert span in {line.strip() for line in cover}, span
        for name in NAMES:
            assert joined[-1].get_text().count(name) == 1, name
        total = 0
        for code, path in paths.items():
            start = starts[code]
            with pdf.open(path) as source:
                assert source.get_toc()[-1][1:] == ["AI contributions",len(source)]
                last = source[-1].get_text()
                for name, ids in NAMES.items():
                    assert last.count(name) == int(code in ids), (name, code)
                compact = lambda s: re.sub(r"\s+", "", s)
                assert compact(source.metadata["title"]) in compact(joined[0].get_text()), code
                for n, page in enumerate(source):
                    target = joined[start+n]
                    assert target.get_pixmap().digest == page.get_pixmap().digest, (code, n)
                    before = {signature(l,start) for l in page.get_links()}
                    after = {signature(l) for l in target.get_links()}
                    assert before == after, (code, n, before-after, after-before)
                    assert len(page.get_links()) == len(target.get_links())
                    for link in target.get_links():
                        if link["kind"] == pdf.LINK_GOTO:
                            assert start <= link["page"] < start+len(source)
                    total += len(before)
        toc = joined.get_toc(False)
        assert [t[2]-1 for t in toc if t[0] == 1] == [0, *starts.values()]
        for _, title, n, dest in toc:
            assert 0 <= dest["page"] == n-1 < len(joined), title
            assert -1 <= dest["to"].y <= joined[n-1].rect.y1+1, title
        print("Verified",len(joined),"pages,",len(toc),"bookmarks and",total,
              "article links. Every article page matches its individual PDF.")


def make(articles):
    paths, starts, spans = info(articles)
    leaves, warnings = typst.compile_with_warnings(str(HERE/"collection.typ"),
                                                   root=str(HERE),sys_inputs=spans)
    if warnings:
        raise ValueError([getattr(w,"diagnostic",str(w)) for w in warnings])
    with pdf.open(stream=leaves,filetype="pdf") as matter, pdf.open() as book:
        if len(matter) != 2:
            raise ValueError("Check the length of the contents and credits.")
        toc = [[1,"Contents",1]]
        book.insert_pdf(matter,from_page=0,to_page=0)
        for code, path in paths.items():
            start = starts[code]
            with pdf.open(path) as article:
                toc.append([1, code+". "+article.metadata["title"], start+1])
                for depth, heading, page, dest in article.get_toc(False):
                    point = {"kind":pdf.LINK_GOTO,"page":start+page-1,
                             "to":dest["to"],"zoom":0.}
                    toc.append([depth+1,heading,start+page,point])
                book.insert_pdf(article)
        book.insert_pdf(matter,from_page=1,to_page=1)
        toc.append([1,END,len(book)])
        book.set_toc(toc,collapse=1)
        page = book[0]
        rows = [(w[4], w[1]) for w in page.get_text("words") if w[0]<83 and w[4] in starts]
        assert [i for i,_ in rows] == list(starts)
        for n,(code,y) in enumerate(rows):
            bottom = rows[n+1][1]-9 if n+1 < len(rows) else y+40
            page.insert_link({"kind":pdf.LINK_GOTO,"from":pdf.Rect(58,y-5,538,bottom),
                              "page":starts[code],"to":pdf.Point(0,0),"zoom":0})
        book.set_metadata({"title":TITLE,"subject":"Four theoretical studies. Research drafts for review.",
                           "keywords":"gravitation, wormholes, wave scattering, tidal forces",
                           "creator":"Typst and PyMuPDF"})
        data = book.tobytes(garbage=4,deflate=True,no_new_id=True)
    check(data,paths,starts,spans)
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dir",type=Path,default=HERE,help="Directory holding the four PDFs")
    p.add_argument("--check",action="store_true",help="Only verify the existing collection")
    opts = p.parse_args()
    if not __debug__ or sys.flags.optimize:
        p.error("Assertions must be enabled.")
    target = opts.dir / BOOK
    if opts.check:
        check(target.read_bytes(),*info(opts.dir))
    else:
        data = make(opts.dir)
        target.write_bytes(data)
        print("Wrote",target)


if __name__ == "__main__":
    main()
