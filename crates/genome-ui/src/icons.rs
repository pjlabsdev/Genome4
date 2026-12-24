//! Symbole der Oberfläche, aus Mindfrei übernommen: dünner Umriss in der Textfarbe, sparsame
//! Akzente. Gerastert wird in genau der Bildschirmgröße, damit die Linien scharf bleiben.

use eframe::egui::{
    self, Color32, ColorImage, Context, Id, Painter, Rect, TextureHandle, TextureOptions, pos2,
    vec2,
};
use resvg::{tiny_skia, usvg};
use std::collections::HashMap;

macro_rules! icons {
    ($($name:ident $file:literal)*) => {
        #[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
        pub enum Icon { $($name),* }

        impl Icon {
            #[cfg(test)]
            const ALL: &[Icon] = &[$(Icon::$name),*];

            fn svg(self) -> &'static str {
                match self {
                    $(Icon::$name => include_str!(concat!("../icons/", $file, ".svg"))),*
                }
            }
        }
    };
}

icons! {
    New "blankPage" Open "open" Start "replayPlay" Stop "macroStop" Fit "onePage"
    WebPage "onlinePicture" Folder "folder" Findings "columns" Steps "multilevel" Log "outline"
    Map "karyotype" Find "find" Panel "navPane" Dark "darkMode"
    Light "lightMode" Up "chevronUp" Down "chevronDown" Left "chevronLeft" Right "chevronRight"
    Keyboard "keyboard" Info "info" Settings "options" Close "close"
    Plus "plus" Minus "minus" ZoomIn "zoomIn" ZoomOut "zoomOut" Focus "focus" Report "print"
    Data "data" Variants "variants" Compare "compare" Family "family" Home "railHome" Back "railBack" Select "select"
    Level1 "level1" Level2 "level2" Level3 "level3"
}

type Key = (Icon, u32, u32, [u8; 4], bool);

#[derive(Default, Clone)]
struct Cache(HashMap<Key, Option<TextureHandle>>);

/// Farben der Symboldateien und ihre Gegenstücke auf dunklem Grund.
const ON_DARK: [(&str, &str); 9] = [
    ("#1E6FD9", "#6FB3F2"),
    ("#8CBDF0", "#2B62A8"),
    ("#C77712", "#F2B765"),
    ("#F2BE6E", "#C98A2B"),
    ("#9A3FB0", "#D793E6"),
    ("#E0A6EC", "#8A3D9B"),
    ("#3A8F46", "#7FD08C"),
    ("#C8372D", "#E8645A"),
    ("#E9857C", "#A8322A"),
];

/// Setzt die Textfarbe ein; `mono` färbt alles in ihr (ausgegraut oder auf gefüllten Knöpfen).
fn colored(svg: &str, c: Color32, mono: bool) -> String {
    let ink = format!("#{:02x}{:02x}{:02x}", c.r(), c.g(), c.b());
    let mut s = svg.to_string();
    if mono {
        for (light, _) in ON_DARK {
            s = s
                .replace(
                    &format!("fill=\"{light}\""),
                    &format!("fill=\"{ink}\" fill-opacity=\"0.3\""),
                )
                .replace(light, &ink);
        }
    } else if u32::from(c.r()) + u32::from(c.g()) + u32::from(c.b()) > 3 * 128 {
        for (light, dark) in ON_DARK {
            s = s.replace(light, dark);
        }
    }
    s.replace("currentColor", &ink)
}

/// Legt waagrechte und senkrechte Strecken auf ganze Bildpunkte (`half`: auf deren Mitte).
fn snapped(path: &tiny_skia::Path, half: bool) -> tiny_skia::Path {
    use tiny_skia::{PathBuilder, PathSegment as S, Point};
    let off = if half { 0.5 } else { 0.0 };
    let (mut xs, mut ys) = (Vec::new(), Vec::new());
    let (mut at, mut start) = (Point::zero(), Point::zero());
    for s in path.segments() {
        let mut straight = |a: Point, b: Point| {
            if (a.x - b.x).abs() < 0.01 && (a.y - b.y).abs() > 0.01 {
                xs.push(a.x);
            } else if (a.y - b.y).abs() < 0.01 {
                ys.push(a.y);
            }
        };
        match s {
            S::MoveTo(p) => (at, start) = (p, p),
            S::LineTo(p) => {
                straight(at, p);
                at = p;
            }
            S::QuadTo(_, p) | S::CubicTo(_, _, p) => at = p,
            S::Close => straight(at, start),
        }
    }
    let on = |list: &[f32], v: f32| {
        if list.iter().any(|x| (x - v).abs() < 0.01) {
            (v - off).round() + off
        } else {
            v
        }
    };
    let f = |p: Point| Point::from_xy(on(&xs, p.x), on(&ys, p.y));
    let mut b = PathBuilder::new();
    for s in path.segments() {
        match s {
            S::MoveTo(p) => b.move_to(f(p).x, f(p).y),
            S::LineTo(p) => b.line_to(f(p).x, f(p).y),
            S::QuadTo(q, p) => b.quad_to(f(q).x, f(q).y, f(p).x, f(p).y),
            S::CubicTo(q, r, p) => {
                b.cubic_to(f(q).x, f(q).y, f(r).x, f(r).y, f(p).x, f(p).y);
            }
            S::Close => b.close(),
        }
    }
    b.finish().unwrap_or_else(|| path.clone())
}

fn paint_of(p: &usvg::Paint, opacity: f32) -> tiny_skia::Paint<'static> {
    let mut out = tiny_skia::Paint {
        anti_alias: true,
        ..Default::default()
    };
    if let usvg::Paint::Color(c) = p {
        out.set_color_rgba8(c.red, c.green, c.blue, (opacity * 255.0).round() as u8);
    }
    out
}

fn draw(g: &usvg::Group, to: tiny_skia::Transform, scale: f32, pm: &mut tiny_skia::Pixmap) {
    let id = tiny_skia::Transform::identity();
    for node in g.children() {
        match node {
            usvg::Node::Group(g) => draw(g, to, scale, pm),
            usvg::Node::Path(p) => {
                let Some(path) = p.data().clone().transform(to.pre_concat(p.abs_transform()))
                else {
                    continue;
                };
                // Rund ein Punkt breit, egal wie groß das Symbol ist, und immer ganze Bildpunkte.
                let w = p
                    .stroke()
                    .map(|s| (s.width().get() * scale).round().max(1.0));
                let path = snapped(&path, w.is_some_and(|w| w as u32 % 2 == 1));
                if let Some(f) = p.fill() {
                    let paint = paint_of(f.paint(), f.opacity().get());
                    pm.fill_path(&path, &paint, tiny_skia::FillRule::Winding, id, None);
                }
                if let (Some(s), Some(width)) = (p.stroke(), w) {
                    let st = tiny_skia::Stroke {
                        width,
                        ..Default::default()
                    };
                    pm.stroke_path(
                        &path,
                        &paint_of(s.paint(), s.opacity().get()),
                        &st,
                        id,
                        None,
                    );
                }
            }
            _ => {}
        }
    }
}

/// `px`: Kantenlänge in Bildpunkten; `scale`: Bildpunkte je Punkt.
fn raster(svg: &str, px: u32, scale: f32) -> Option<ColorImage> {
    let tree = usvg::Tree::from_str(svg, &usvg::Options::default()).ok()?;
    let mut pm = tiny_skia::Pixmap::new(px, px)?;
    let k = px as f32 / tree.size().width();
    let to = tiny_skia::Transform::from_scale(k, k);
    draw(tree.root(), to, scale, &mut pm);
    let size = [px as usize, px as usize];
    Some(ColorImage::from_rgba_premultiplied(size, pm.data()))
}

fn texture(ctx: &Context, key: Key, c: Color32) -> Option<TextureHandle> {
    let id = Id::unique("symbole");
    if let Some(t) = ctx.data(|d| d.get_temp::<Cache>(id).and_then(|m| m.0.get(&key).cloned())) {
        return t;
    }
    let (icon, px, scale, _, mono) = key;
    let image = raster(&colored(icon.svg(), c, mono), px, scale as f32 / 100.0);
    let t =
        image.map(|i| ctx.load_texture(format!("symbol-{icon:?}-{px}"), i, TextureOptions::LINEAR));
    ctx.data_mut(|d| {
        d.get_temp_mut_or_default::<Cache>(id)
            .0
            .insert(key, t.clone());
    });
    t
}

/// Zeichnet ein Symbol mittig um `center`. `mono`: alles in der Farbe `ink`.
pub fn paint(q: &Painter, center: egui::Pos2, size: f32, icon: Icon, ink: Color32, mono: bool) {
    let ppp = q.ctx().pixels_per_point();
    let px = (size * ppp).round().max(1.0) as u32;
    let r = Rect::from_center_size(center, vec2(size, size));
    let min = pos2((r.min.x * ppp).round() / ppp, (r.min.y * ppp).round() / ppp);
    let r = Rect::from_min_size(min, vec2(px as f32 / ppp, px as f32 / ppp));
    let opaque = ink.to_opaque();
    let key = (
        icon,
        px,
        (ppp * 100.0).round() as u32,
        opaque.to_array(),
        mono,
    );
    if let Some(t) = texture(q.ctx(), key, opaque) {
        let all = Rect::from_min_max(pos2(0.0, 0.0), pos2(1.0, 1.0));
        q.image(t.id(), r, all, Color32::WHITE);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_icon_renders() {
        for i in Icon::ALL {
            for mono in [false, true] {
                let svg = colored(i.svg(), Color32::from_gray(40), mono);
                let image = raster(&svg, 20, 1.0).unwrap();
                assert!(image.pixels().iter().any(|p| p.a() > 0), "{i:?}");
            }
        }
    }
}
