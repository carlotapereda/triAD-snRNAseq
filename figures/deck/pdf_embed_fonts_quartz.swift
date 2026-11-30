// Re-record a PDF through macOS Quartz so referenced base-14 fonts (R's pdf() Helvetica) are embedded
// as TrueType subsets; vector content and live text are kept. Used 2026-11-17 for Fig 3a and ED 4f/g.
// usage: swift figures/deck/pdf_embed_fonts_quartz.swift in.pdf out.pdf
import Foundation
import CoreGraphics
// Re-record every page of a PDF through Quartz so referenced base-14 fonts are embedded.
let args = CommandLine.arguments
let src = URL(fileURLWithPath: args[1]), dst = URL(fileURLWithPath: args[2])
guard let doc = CGPDFDocument(src as CFURL) else { print("cannot open"); exit(1) }
var box = doc.page(at: 1)!.getBoxRect(.mediaBox)
guard let ctx = CGContext(dst as CFURL, mediaBox: &box, nil) else { print("cannot create"); exit(1) }
for i in 1...doc.numberOfPages {
    let page = doc.page(at: i)!
    var b = page.getBoxRect(.mediaBox)
    ctx.beginPage(mediaBox: &b)
    ctx.drawPDFPage(page)
    ctx.endPage()
}
ctx.closePDF()
print("wrote \(dst.path)")
