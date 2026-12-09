// Core Graphics drawing surface for every track / read panel: one NSView draws a whole panel in one pass
// (culled to the dirty rect), with hover tooltips, click and copy context-menu hit regions. SwiftUI hosts it
// with `PainterHost` (fixed size) or `ScrollPainterHost` (tall panels: only the visible part is drawn).
import AppKit
import SwiftUI

/// One drawable panel. Coordinates are flipped (y down), in points.
class Painter {
    var size: CGSize = .zero
    /// The view drawing this painter (for popup menus).
    weak var hostView: NSView?
    var regions = Regions()
    func draw(_ g: Gfx, dirty: CGRect) {}
    func tooltip(at p: CGPoint) -> String? { regions.hit(p)?.tip }
    func click(at p: CGPoint) -> Bool {
        guard let a = regions.hit(p, clickable: true)?.action else { return false }
        a(); return true
    }
    func isClickable(at p: CGPoint) -> Bool { regions.hit(p, clickable: true) != nil }
    /// Context menu: (title, text copied to the pasteboard).
    func menu(at p: CGPoint) -> [(String, String)] { regions.hit(p)?.copy ?? [] }
}

struct Regions {
    struct R {
        var rect: CGRect
        var tip: String?
        var action: (() -> Void)?
        var copy: [(String, String)]?
    }
    private(set) var items: [R] = []
    mutating func add(_ rect: CGRect, tip: String?, action: (() -> Void)? = nil, copy: [(String, String)]? = nil) {
        items.append(R(rect: rect.insetBy(dx: rect.width < 4 ? -2 : 0, dy: rect.height < 4 ? -2 : 0), tip: tip,
                       action: action, copy: copy))
    }
    /// Topmost (last added) region at `p`.
    func hit(_ p: CGPoint, clickable: Bool = false) -> R? {
        for r in items.reversed() where r.rect.contains(p) && (!clickable || r.action != nil) { return r }
        if !clickable { return nil }
        return nil
    }
}

/// Drawing helpers over a CGContext (flipped view, y down).
struct Gfx {
    let ctx: CGContext
    func fill(_ r: CGRect, _ c: NSColor) { ctx.setFillColor(c.cgColor); ctx.fill(r) }
    func stroke(_ r: CGRect, _ c: NSColor, _ w: CGFloat = 1, dash: [CGFloat]? = nil) {
        ctx.saveGState(); ctx.setStrokeColor(c.cgColor); ctx.setLineWidth(w)
        if let dash { ctx.setLineDash(phase: 0, lengths: dash) }
        ctx.stroke(r); ctx.restoreGState()
    }
    func line(_ x1: CGFloat, _ y1: CGFloat, _ x2: CGFloat, _ y2: CGFloat, _ c: NSColor, _ w: CGFloat = 1,
              dash: [CGFloat]? = nil) {
        ctx.saveGState(); ctx.setStrokeColor(c.cgColor); ctx.setLineWidth(w)
        if let dash { ctx.setLineDash(phase: 0, lengths: dash) }
        ctx.move(to: CGPoint(x: x1, y: y1)); ctx.addLine(to: CGPoint(x: x2, y: y2)); ctx.strokePath()
        ctx.restoreGState()
    }
    func fillPath(_ c: NSColor, _ build: (CGMutablePath) -> Void) {
        let p = CGMutablePath(); build(p)
        ctx.setFillColor(c.cgColor); ctx.addPath(p); ctx.fillPath()
    }
    func strokePath(_ c: NSColor, _ w: CGFloat = 1, dash: [CGFloat]? = nil, _ build: (CGMutablePath) -> Void) {
        let p = CGMutablePath(); build(p)
        ctx.saveGState(); ctx.setStrokeColor(c.cgColor); ctx.setLineWidth(w)
        if let dash { ctx.setLineDash(phase: 0, lengths: dash) }
        ctx.addPath(p); ctx.strokePath(); ctx.restoreGState()
    }
    enum Anchor { case left, center, right }
    /// Text with its baseline at `y` (as SVG text).
    @discardableResult
    func text(_ s: String, _ x: CGFloat, _ y: CGFloat, font: NSFont = .systemFont(ofSize: 10), color: NSColor = P.fg,
              anchor: Anchor = .left, bold: Bool = false) -> CGFloat {
        let f = bold ? NSFontManager.shared.convert(font, toHaveTrait: .boldFontMask) : font
        let a = NSAttributedString(string: s, attributes: [.font: f, .foregroundColor: color])
        let w = a.size().width
        let x0 = anchor == .left ? x : anchor == .center ? x - w / 2 : x - w
        a.draw(at: CGPoint(x: x0, y: y - f.ascender))
        return w
    }
    func attributed(_ a: NSAttributedString, _ x: CGFloat, baseline y: CGFloat, ascender: CGFloat) {
        a.draw(at: CGPoint(x: x, y: y - ascender))
    }
    /// Box with a pointed end in the strand direction (tracks.js arrow) + optional chevrons inside.
    func arrow(_ x0: CGFloat, _ x1: CGFloat, _ y: CGFloat, _ h: CGFloat, strand: String?, _ c: NSColor,
               chevrons: Bool = true, outline: NSColor? = nil, outlineDash: [CGFloat]? = nil) {
        let w = max(1, x1 - x0), head = min(5, w * 0.5)
        let p = CGMutablePath()
        if strand == "+" {
            p.move(to: CGPoint(x: x0, y: y)); p.addLine(to: CGPoint(x: x1 - head, y: y))
            p.addLine(to: CGPoint(x: x1, y: y + h / 2)); p.addLine(to: CGPoint(x: x1 - head, y: y + h))
            p.addLine(to: CGPoint(x: x0, y: y + h)); p.closeSubpath()
        } else if strand == "-" {
            p.move(to: CGPoint(x: x1, y: y)); p.addLine(to: CGPoint(x: x0 + head, y: y))
            p.addLine(to: CGPoint(x: x0, y: y + h / 2)); p.addLine(to: CGPoint(x: x0 + head, y: y + h))
            p.addLine(to: CGPoint(x: x1, y: y + h)); p.closeSubpath()
        } else {
            p.addRect(CGRect(x: x0, y: y, width: w, height: h))
        }
        ctx.setFillColor(c.cgColor); ctx.addPath(p); ctx.fillPath()
        if let outline {
            ctx.saveGState(); ctx.setStrokeColor(outline.cgColor); ctx.setLineWidth(1.2)
            if let outlineDash { ctx.setLineDash(phase: 0, lengths: outlineDash) }
            ctx.addPath(p); ctx.strokePath(); ctx.restoreGState()
        }
        if chevrons && w > 16 && (strand == "+" || strand == "-") {
            chevronRow(x0 + 3, x1 - head - 2, y + h / 2, min(3, h / 2 - 1), strand: strand!,
                       NSColor.white.withAlphaComponent(0.85), every: 12, width: 1.2)
        }
    }
    /// > > > (or < < <) between x0..x1 centred on y.
    func chevronRow(_ x0: CGFloat, _ x1: CGFloat, _ y: CGFloat, _ r: CGFloat, strand: String, _ c: NSColor,
                    every: CGFloat = 12, width: CGFloat = 1) {
        guard x1 - x0 >= 6, r > 0 else { return }
        strokePath(c, width) { p in
            var xx = x0 + every / 2
            while xx < x1 - 2 {
                if strand == "-" {
                    p.move(to: CGPoint(x: xx + r, y: y - r)); p.addLine(to: CGPoint(x: xx, y: y))
                    p.addLine(to: CGPoint(x: xx + r, y: y + r))
                } else {
                    p.move(to: CGPoint(x: xx - r, y: y - r)); p.addLine(to: CGPoint(x: xx, y: y))
                    p.addLine(to: CGPoint(x: xx - r, y: y + r))
                }
                xx += every
            }
        }
    }
}

// MARK: - the NSView

final class PainterView: NSView {
    var painter: Painter { didSet { painter.hostView = self; needsDisplay = true; HoverTip.shared.hide() } }
    private var tracking: NSTrackingArea?

    init(painter: Painter) {
        self.painter = painter
        super.init(frame: CGRect(origin: .zero, size: painter.size))
        painter.hostView = self
    }
    required init?(coder: NSCoder) { fatalError() }

    override var isFlipped: Bool { true }
    override var isOpaque: Bool { false }
    override var intrinsicContentSize: NSSize { painter.size }

    override func draw(_ dirtyRect: NSRect) {
        guard let ctx = NSGraphicsContext.current?.cgContext else { return }
        painter.draw(Gfx(ctx: ctx), dirty: dirtyRect)
    }
    override func viewDidChangeEffectiveAppearance() { super.viewDidChangeEffectiveAppearance(); needsDisplay = true }

    override func updateTrackingAreas() {
        super.updateTrackingAreas()
        if let t = tracking { removeTrackingArea(t) }
        let t = NSTrackingArea(rect: bounds, options: [.mouseMoved, .mouseEnteredAndExited, .activeInKeyWindow,
                                                       .inVisibleRect], owner: self)
        addTrackingArea(t); tracking = t
    }
    override func mouseMoved(with e: NSEvent) {
        let p = convert(e.locationInWindow, from: nil)
        if let tip = painter.tooltip(at: p), !tip.isEmpty { HoverTip.shared.show(tip, near: e) } else { HoverTip.shared.hide() }
        if painter.isClickable(at: p) { NSCursor.pointingHand.set() } else { NSCursor.arrow.set() }
    }
    override func mouseExited(with e: NSEvent) { HoverTip.shared.hide(); NSCursor.arrow.set() }
    override func mouseDown(with e: NSEvent) {
        let p = convert(e.locationInWindow, from: nil)
        if !painter.click(at: p) { super.mouseDown(with: e) }
    }
    override func menu(for e: NSEvent) -> NSMenu? {
        let p = convert(e.locationInWindow, from: nil)
        let items = painter.menu(at: p)
        guard !items.isEmpty else { return nil }
        let m = NSMenu()
        for (t, s) in items {
            let it = NSMenuItem(title: t, action: #selector(copyItem(_:)), keyEquivalent: "")
            it.target = self; it.representedObject = s
            m.addItem(it)
        }
        return m
    }
    @objc private func copyItem(_ sender: NSMenuItem) {
        if let s = sender.representedObject as? String { copyToPasteboard(s) }
    }
    override func viewWillMove(toWindow newWindow: NSWindow?) {
        if newWindow == nil { HoverTip.shared.hide() }
        super.viewWillMove(toWindow: newWindow)
    }
}

/// Fixed-size panel.
struct PainterHost: NSViewRepresentable {
    let painter: Painter
    func makeNSView(context: Context) -> PainterView { PainterView(painter: painter) }
    func updateNSView(_ v: PainterView, context: Context) {
        v.painter = painter
        v.invalidateIntrinsicContentSize()
    }
    func sizeThatFits(_ proposal: ProposedViewSize, nsView: PainterView, context: Context) -> CGSize? { painter.size }
}

/// Tall panel in its own scroll view (max height); AppKit only draws the visible rows.
struct ScrollPainterHost: NSViewRepresentable {
    let painter: Painter
    let maxHeight: CGFloat
    func makeNSView(context: Context) -> NSScrollView {
        let sv = PassThroughScrollView()
        sv.hasVerticalScroller = true; sv.hasHorizontalScroller = false
        sv.drawsBackground = false; sv.borderType = .noBorder
        sv.documentView = PainterView(painter: painter)
        sv.documentView?.frame = CGRect(origin: .zero, size: painter.size)
        return sv
    }
    func updateNSView(_ sv: NSScrollView, context: Context) {
        guard let v = sv.documentView as? PainterView else { return }
        let same = v.painter === painter
        v.painter = painter
        v.frame = CGRect(origin: .zero, size: painter.size)
        if !same { sv.contentView.scroll(to: .zero); sv.reflectScrolledClipView(sv.contentView) }
    }
    func sizeThatFits(_ proposal: ProposedViewSize, nsView: NSScrollView, context: Context) -> CGSize? {
        CGSize(width: painter.size.width, height: min(maxHeight, painter.size.height))
    }
}

// MARK: - hover tooltip (immediate, follows the pointer, like the web app's #tooltip)

@MainActor
final class HoverTip {
    static let shared = HoverTip()
    private let panel: NSPanel
    private let label: NSTextField
    private init() {
        panel = NSPanel(contentRect: .zero, styleMask: [.borderless, .nonactivatingPanel], backing: .buffered, defer: true)
        panel.isOpaque = false; panel.backgroundColor = .clear; panel.hasShadow = true
        panel.level = .popUpMenu; panel.ignoresMouseEvents = true; panel.isReleasedWhenClosed = false
        let box = NSVisualEffectView()
        box.material = .toolTip; box.state = .active; box.wantsLayer = true; box.layer?.cornerRadius = 5
        label = NSTextField(wrappingLabelWithString: "")
        label.font = .monospacedSystemFont(ofSize: 11, weight: .regular)
        label.textColor = .labelColor; label.maximumNumberOfLines = 0
        label.translatesAutoresizingMaskIntoConstraints = false
        box.addSubview(label)
        NSLayoutConstraint.activate([
            label.leadingAnchor.constraint(equalTo: box.leadingAnchor, constant: 7),
            label.trailingAnchor.constraint(equalTo: box.trailingAnchor, constant: -7),
            label.topAnchor.constraint(equalTo: box.topAnchor, constant: 4),
            label.bottomAnchor.constraint(equalTo: box.bottomAnchor, constant: -4)])
        panel.contentView = box
    }
    func show(_ text: String, near e: NSEvent) {
        guard let w = e.window else { return }
        if label.stringValue != text {
            label.stringValue = text
            label.preferredMaxLayoutWidth = 520
        }
        let size = label.fittingSize
        let sz = CGSize(width: min(534, size.width + 14), height: size.height + 8)
        let mouse = w.convertPoint(toScreen: e.locationInWindow)
        let screen = w.screen?.visibleFrame ?? .infinite
        var x = mouse.x + 14, y = mouse.y - 14 - sz.height
        if x + sz.width > screen.maxX - 4 { x = mouse.x - sz.width - 14 }
        if y < screen.minY + 4 { y = mouse.y + 14 }
        panel.setFrame(CGRect(x: x, y: y, width: sz.width, height: sz.height), display: true)
        if !panel.isVisible { panel.orderFront(nil) }
    }
    func hide() { if panel.isVisible { panel.orderOut(nil) } }
}
