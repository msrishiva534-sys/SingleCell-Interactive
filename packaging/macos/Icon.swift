// Generate the 10 PNGs expected by iconutil. Only standard macOS drawing APIs are used.
// Run with: xcrun swift Icon.swift "SingleCell Interactive.iconset"
import AppKit
import ImageIO
import UniformTypeIdentifiers

let space = CGColorSpace(name: CGColorSpace.sRGB)!

func color(_ hex: Int, _ opacity: CGFloat = 1) -> CGColor {
    let rgb = [16, 8, 0].map { CGFloat((hex >> $0) & 255) / 255 }
    return CGColor(colorSpace: space, components: rgb + [opacity])!
}

// Each group has a translucent membrane around a darker nucleus.
// The small dots repeat its colour to suggest neighbouring cells.
struct Cluster {
    let light, mid, dark: Int
    let cell: (CGFloat, CGFloat, CGFloat)
    let dots: [(CGFloat, CGFloat, CGFloat)]
}

let groups = [
    Cluster(light: 0x60E1CC, mid: 0x04B3AA, dark: 0x007874,
            cell: (371, 365, 132),
            dots: [(193, 338, 33), (240, 221, 48), (390, 183, 25),
                   (517, 248, 42), (209, 477, 46), (537, 414, 25)]),
    Cluster(light: 0xFFAE86, mid: 0xFF755F, dark: 0xC93C42,
            cell: (703, 446, 123),
            dots: [(628, 253, 55), (761, 251, 30), (822, 328, 29),
                   (804, 599, 45), (541, 514, 35), (675, 630, 36)]),
    Cluster(light: 0x5684A0, mid: 0x264966, dark: 0x102238,
            cell: (442, 678, 133),
            dots: [(239, 636, 47), (318, 537, 29), (266, 766, 31),
                   (586, 806, 42), (693, 765, 28), (611, 685, 22)])
]

func render(_ pixels: Int) -> CGImage {
    let ctx = CGContext(data: nil, width: pixels, height: pixels, bitsPerComponent: 8,
                        bytesPerRow: pixels * 4, space: space,
                        bitmapInfo: CGImageAlphaInfo.premultipliedLast.rawValue)!
    let scale = CGFloat(pixels) / 1024
    ctx.translateBy(x: 0, y: CGFloat(pixels))
    ctx.scaleBy(x: scale, y: -scale)
    ctx.setShouldAntialias(true)
    ctx.setAllowsAntialiasing(true)

    func disk(_ x: CGFloat, _ y: CGFloat, _ r: CGFloat) -> CGPath {
        CGPath(ellipseIn: CGRect(x: x-r, y: y-r, width: 2*r, height: 2*r), transform: nil)
    }

    func fill(_ path: CGPath, _ ink: CGColor) {
        ctx.setFillColor(ink)
        ctx.addPath(path)
        ctx.fillPath()
    }

    func shade(_ path: CGPath, _ colors: [CGColor], from: CGPoint, to: CGPoint) {
        ctx.saveGState()
        ctx.addPath(path)
        ctx.clip()
        let gradient = CGGradient(colorsSpace: space, colors: colors as CFArray, locations: nil)!
        ctx.drawLinearGradient(gradient, start: from, end: to,
                               options: [.drawsBeforeStartLocation, .drawsAfterEndLocation])
        ctx.restoreGState()
    }

    // Keep the standard macOS transparent margin. A subtle edge keeps the ivory tile
    // legible against both light and dark desktops.
    let tile = CGPath(roundedRect: CGRect(x: 100, y: 100, width: 824, height: 824),
                      cornerWidth: 190, cornerHeight: 190, transform: nil)
    ctx.saveGState()
    ctx.setShadow(offset: CGSize(width: 0, height: -14 * scale), blur: 24 * scale,
                  color: color(0x152638, 0.26))
    fill(tile, color(0xFFFDF6))
    ctx.restoreGState()
    shade(tile, [color(0xFFFFFC), color(0xFFFBF2), color(0xF2EAD9)],
          from: CGPoint(x: 370, y: 100), to: CGPoint(x: 640, y: 920))
    ctx.addPath(tile)
    ctx.setLineWidth(3)
    ctx.setStrokeColor(color(0x3D352C, 0.14))
    ctx.strokePath()

    for group in groups {
        let (x, y, radius) = group.cell
        // A reduced constellation keeps neighbouring cells separate at Dock sizes.
        for (a, b, size) in group.dots {
            if pixels <= 32 && size < 40 { continue }
            let r = pixels <= 32 ? size * 1.05 : size
            shade(disk(a, b, r), [color(group.mid), color(group.dark)],
                  from: CGPoint(x: a, y: b-r), to: CGPoint(x: a+r/2, y: b+2*r))
        }
        let membrane = disk(x, y, radius)
        shade(membrane, [color(group.light), color(group.mid), color(group.dark)],
              from: CGPoint(x: x-0.4*radius, y: y-radius),
              to: CGPoint(x: x+0.4*radius, y: y+radius))
        let nucleus = disk(x+0.06*radius, y+0.08*radius, 0.55*radius)
        shade(nucleus, [color(group.dark), color(group.dark, 0.6)],
              from: CGPoint(x: x, y: y-0.45*radius), to: CGPoint(x: x, y: y+0.5*radius))
        if pixels >= 64 {
            fill(disk(x-0.47*radius, y-0.46*radius, 0.103*radius), color(0xFFFFFF, 0.82))
            fill(disk(x-0.18*radius, y-0.65*radius, 0.048*radius), color(0xFFFFFF, 0.68))
        }
    }
    return ctx.makeImage()!
}

guard CommandLine.arguments.count == 2 else {
    fputs("Usage: swift Icon.swift OUTPUT.iconset\n", stderr)
    exit(2)
}
let output = URL(fileURLWithPath: CommandLine.arguments[1], isDirectory: true)
try FileManager.default.createDirectory(at: output, withIntermediateDirectories: true)
for points in [16, 32, 128, 256, 512] {
    for density in [1, 2] {
        let suffix = density == 2 ? "@2x" : ""
        let file = output.appendingPathComponent("icon_\(points)x\(points)\(suffix).png")
        guard let writer = CGImageDestinationCreateWithURL(file as CFURL, UTType.png.identifier as CFString, 1, nil) else {
            fputs("Cannot create \(file.path)\n", stderr)
            exit(1)
        }
        CGImageDestinationAddImage(writer, render(points * density), nil)
        guard CGImageDestinationFinalize(writer) else {
            fputs("Cannot write \(file.path)\n", stderr)
            exit(1)
        }
    }
}
