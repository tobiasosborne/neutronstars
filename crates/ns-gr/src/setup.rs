//! The constants of the pixel kernel, in double-double. The kernel gets them
//! rounded once, so each carries half a unit in the last place and nothing else.
use crate::camera::{Camera, Projection, boost_matrix};
use crate::exact::{self, C_CGS, Ends};
use crate::pixel::{ANCHOR_TAN, Consts, Literals, POL_SCALE};
use crate::real::{Dd, Real};
use crate::star::Star;
use crate::vec3::*;

/// Where the maps start: `u_0` of the star map, `(y_0, g_0)` of the sky map.
pub(crate) struct Starts {
    pub u0: f64,
    pub y0: f64,
    pub g0: f64,
}

/// Directions are normalised here once more, and `gamma` belongs to
/// `u = gamma v`: the inputs carry rounding of their own.
pub(crate) fn constants(star: &Star, cam: &Camera, ends: &Ends<Dd>, at: &Starts) -> Consts<Dd> {
    let ev = &cam.ev;
    let of = Dd::new;
    let one = of(1.0);
    let up = |v: V3| v.map(of);
    let (vr, vc) = (ends.vr, ends.vc);
    let kappa = Ends::rtq(vc) / Ends::rtq(vr);
    let kappa2 = kappa * kappa;
    let axis = unit(up(star.axis), "spin axis");
    let meridian = unit_orthogonal(up(star.meridian), axis, "meridian");
    let r_hat = unit(up(ev.position), "camera position");

    // e2 = axis x r_hat has no spin component; any normal will do on the pole
    let side = cross(axis, r_hat);
    let e2 = if norm(side).hi > 1e-9 { unit(side, "e2") } else { cross(axis, meridian) };
    let e2 = unit_orthogonal(e2, r_hat, "e2");
    let e1 = cross(e2, r_hat);
    let (ct, st) = (dot(axis, r_hat), -dot(axis, e1));

    let fwd = unit(up(cam.legs[2]), "image axis");
    let right = unit_orthogonal(up(cam.legs[0]), fwd, "image right");
    let legs = [right, cross(right, fwd), fwd];
    let m = boost_matrix(scale(up(ev.velocity), of(ev.gamma)), &legs);
    let form = |a: [Dd; 3], s: Dd| -> [Dd; 4] { std::array::from_fn(|j| s * dot(a, [m[0][j], m[1][j], m[2][j]])) };

    let (omega, unit_t) = (of(star.omega), of(star.rg) / of(C_CGS));
    let delay0 = exact::radial_time_rg(ends) * unit_t;
    // longitude of x' = r_hat sin Theta + e1 cos Theta at the emission time of
    // the radial ray
    let xp = combine(st, r_hat, ct, e1, of(0.0), e1);
    let turn = Dd::PI.scale(2.0);
    let wrap = |x: Dd| x - turn * of((x.hi / turn.hi).round());
    let spin = wrap(omega * (of(ev.t) - delay0));
    let lon0 = wrap(dot(xp, cross(axis, meridian)).atan2(dot(xp, meridian)) - spin);
    let (sin0, cos0) = lon0.sin_cos();

    let s = omega * of(star.radius) / of(C_CGS) / (one - vr).sqrt();
    let er = ((one - vc) / (one - vr)).sqrt();
    // lk = (r_cam/R) kappa is the same number (gr.impact-parameter-max)
    let lk = er;
    let f_px = match cam.projection {
        Projection::Pinhole { f_px } | Projection::Equidistant { f_px } => f_px,
    };
    Consts {
        form: [form(r_hat, -one), form(e1, one / kappa), form(e2, one / kappa), m[3]],
        // cos^2 alpha = 1 - sin^2 xi/kappa^2 = (cos^2 xi - delta^2)/kappa^2:
        // the form that does not cancel for this camera
        near: [one / kappa2, ends.one_minus_kappa2() / kappa2],
        kappa2,
        irt_fc: one / (one - vc).sqrt(),
        axes: [r_hat, e1, e2],
        st,
        ct,
        lon0,
        lon0_sc: [sin0, cos0],
        lk,
        lk_st: lk * st,
        lk_ct: lk * ct,
        er,
        er_s: er * s,
        er_s_st: er * s * st,
        s,
        s_lk_st: s * lk * st,
        sq: s * s,
        half_sq: (s * s).scale(0.5),
        phase: omega * unit_t,
        delay0,
        delay1: unit_t,
        // the columns of m without the energy: spatial static components of the legs
        legs: [0, 1, 2].map(|j| {
            let b = [m[0][j], m[1][j], m[2][j]];
            [dot(b, e1).scale(POL_SCALE), dot(b, e2).scale(POL_SCALE)]
        }),
        u_star0: of(at.u0),
        u_star_max: of(1.0 + at.u0),
        y_sky0: of(at.y0),
        u_sky_min: of(at.g0),
        u_sky_max: of(2.0 - at.y0),
        invf: one / of(f_px),
        lit: Literals {
            one,
            atan: [-one / of(3.0), one / of(5.0), -one / of(7.0), one / of(9.0)],
            anchor_tan: of(ANCHOR_TAN),
            tau: turn,
            inv_tau: one / turn,
        },
    }
}
