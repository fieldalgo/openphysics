use solidcraft_kernel as kernel;
use kernel::api::record::{Loop2, Plane, Region2, Vec2, Vec3};
use kernel::history::FaceOrigin;
use kernel::PathSeg;
use std::f64::consts::PI;
use std::time::Instant;

fn v(x: f64, y: f64, z: f64) -> Vec3 { Vec3::new(x, y, z) }
fn p2(x: f64, y: f64) -> Vec2 { Vec2::new(x, y) }
fn plane(o: Vec3, x: Vec3, y: Vec3) -> Plane { Plane { origin: o, x, y } }
fn circle(r: f64) -> Region2 { Region2 { outer: Loop2::circle(p2(0., 0.), r), holes: vec![] } }
fn square(a: f64) -> Region2 { Region2 { outer: Loop2::polygon(&[p2(-a / 2., -a / 2.), p2(a / 2., -a / 2.), p2(a / 2., a / 2.), p2(-a / 2., a / 2.)]), holes: vec![] } }

fn kind(b: &kernel::Body, f: usize) -> String {
    use kernel::{FaceSurface as S, FaceSurfaceKind as K};
    match kernel::face_surface_kind(b, f) {
        K::Analytic(S::Plane { .. }) => "plane".into(),
        K::Analytic(S::Cylinder { radius, .. }) => format!("cyl r{radius:.3}"),
        K::Analytic(S::Cone { .. }) => "cone".into(),
        K::Analytic(S::Sphere { .. }) => "sphere".into(),
        K::Analytic(S::Torus { major, minor, .. }) => format!("torus R{major:.3} r{minor:.3}"),
        K::Spline => "spline".into(),
        _ => "other".into(),
    }
}

fn report(name: &str, made: Result<kernel::Body, kernel::KernelError>, expect: Option<f64>, t: Instant) {
    let dt = t.elapsed().as_secs_f64();
    match made {
        Err(e) => println!("{name}: ERR ({dt:.2}s) {e}"),
        Ok(b) => {
            let m = kernel::measure(&b);
            let vol = m.as_ref().map(|m| m.volume).unwrap_or(f64::NAN);
            let valid = b.validity();
            let rel = expect.map(|e| format!(" expect {e:.6} rel {:.1e}", (vol - e) / e)).unwrap_or_default();
            println!("{name}: V {vol:.6}{rel} faces {} regions {} valid {} ({dt:.2}s)", b.face_count(), b.material_region_count(), if valid.is_empty() { "yes".to_string() } else { format!("NO {:?}", &valid[..valid.len().min(2)]) });
            let h = b.history();
            for f in 0..b.face_count() {
                let o = h.as_ref().and_then(|h| h.faces.get(f)).map(|p| {
                    p.origins.iter().map(|o| match o {
                        FaceOrigin::Profile { segment } => format!("Profile{segment}"),
                        FaceOrigin::Cap { end } => format!("Cap{}", if *end { "End" } else { "Start" }),
                        other => format!("{other:?}"),
                    }).collect::<Vec<_>>().join(",") + &format!(" {:?}", p.change)
                }).unwrap_or_else(|| "no history".into());
                println!("   face {f}: {} | {o}", kind(&b, f));
            }
        }
    }
}

fn main() {
    let out = std::env::args().nth(1).unwrap();
    let xy = plane(v(0., 0., 0.), v(1., 0., 0.), v(0., 1., 0.));
    let xz = plane(v(3., 0., 0.), v(1., 0., 0.), v(0., 0., 1.));
    let at = |z: f64| plane(v(0., 0., z), v(1., 0., 0.), v(0., 1., 0.));
    let sq = |a: f64| Loop2::polygon(&[p2(-a / 2., -a / 2.), p2(a / 2., -a / 2.), p2(a / 2., a / 2.), p2(-a / 2., a / 2.)]);
    let bodies: Vec<(&str, kernel::Body)> = vec![
        ("helix_circle_R3_r0.5_p2_n2", kernel::sweep_helix(&xz, &circle(0.5), v(0., 0., 0.), v(0., 0., 1.), 2., 2.).unwrap()),
        ("helix_circle_R3_r0.5_p2_n20", kernel::sweep_helix(&xz, &circle(0.5), v(0., 0., 0.), v(0., 0., 1.), 2., 20.).unwrap()),
        ("helix_square_1_R3_p2_n2", kernel::sweep_helix(&xz, &square(1.), v(0., 0., 0.), v(0., 0., 1.), 2., 2.).unwrap()),
        ("loft_circle_r2_r1_h3", kernel::loft(&[(at(0.), Loop2::circle(p2(0., 0.), 2.)), (at(3.), Loop2::circle(p2(0., 0.), 1.))]).unwrap()),
        ("loft_smooth_squares_2_1_2", kernel::loft(&[(at(0.), sq(2.)), (at(1.), sq(1.)), (at(2.), sq(2.))]).unwrap()),
        ("loft_smooth_circles_5_3_5_h10", kernel::loft(&[(at(0.), Loop2::circle(p2(0., 0.), 5.)), (at(5.), Loop2::circle(p2(0., 0.), 3.)), (at(10.), Loop2::circle(p2(0., 0.), 5.))]).unwrap()),
        ("sweep_arc90_R5_r1", kernel::sweep(&xy, &circle(1.), &[PathSeg::Arc { a: v(0., 0., 0.), center: v(5., 0., 0.), axis: v(0., 1., 0.), angle: PI / 2. }]).unwrap()),
    ];
    for (name, b) in &bodies {
        let text = kernel::step_export(&[b], "openphysics probe").unwrap();
        std::fs::write(format!("{out}/{name}.step"), &text).unwrap();
        let back = kernel::step_import(&text).unwrap();
        let kinds: Vec<String> = (0..b.face_count()).map(|f| kind(b, f)).collect();
        println!("{name}\tV {:.9}\tfaces {}\tdirect kinds {:?}", kernel::measure(b).unwrap().volume, b.face_count(), kinds);
        let _ = back;
    }
}
