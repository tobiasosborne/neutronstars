import re,sys
root=sys.argv[1].rstrip('/')+'/crates/'   # a throwaway COPY of the workspace
def sub(f,old,new):
    p=root+f; s=open(p).read(); n=s.count(old)
    assert n==1,(f,old,n)
    open(p,'w').write(s.replace(old,new))
open(root+'ns-core/src/lib.rs','a').write('''
/// AUDIT ONLY: runtime-selected mutant.
#[inline]
pub fn mutant(n: u32) -> bool {
    static M: std::sync::OnceLock<u32> = std::sync::OnceLock::new();
    *M.get_or_init(|| std::env::var("AUDIT_MUT").ok().and_then(|v| v.parse().ok()).unwrap_or(0)) == n
}
''')
M='ns_core::mutant'
S='ns-render/src/stars.rs'; D='ns-render/src/disc.rs'; F='ns-render/src/frame.rs'
sub(S,'Some((px, py, d, mag * d * self.inv_lapse2 / self.view.lapse))',f'Some((px, py, d, if {M}(1) {{ mag * d }} else {{ mag * d * self.inv_lapse2 / self.view.lapse }}))')
sub(S,'let g = c((self.inv_lapse2 / self.view.lapse) as f32);',f'let g = c(if {M}(2) {{ 1.0 }} else {{ (self.inv_lapse2 / self.view.lapse) as f32 }});')
sub(D,'let g3 = g * g * g;',f'let g3 = if {M}(3) {{ g * g }} else {{ g * g * g }};')
sub(D,'g3 * (i[1] * s2 - i[2] * c2), g3 * i[3]];',f'g3 * (i[1] * s2 - i[2] * c2) * if {M}(5) {{ -1.0 }} else {{ 1.0 }}, g3 * i[3] * if {M}(4) {{ -1.0 }} else {{ 1.0 }}];')
sub('flyby/src/session.rs','ev.t_s - self.optics.light_delay_s(ev.r_cm);',f'ev.t_s - self.optics.light_delay_s(ev.r_cm) * if {M}(6) {{ -1.0 }} else {{ 1.0 }};')
sub(F,'1.0 - crate::limb::moments(&p).area / crate::limb::polygon_area(&p)',f'{{ let a = crate::limb::moments(&p).area / crate::limb::polygon_area(&p); if {M}(7) {{ a }} else if {M}(8) {{ 0.0 }} else {{ 1.0 - a }} }}')
sub(F,'let dt = (d / ctx.view.lapse) as f32;',f'let dt = (d / if {M}(9) {{ 1.0 }} else {{ ctx.view.lapse }}) as f32;')
sub(D,'nu, view.lapse / lapse_star, |t| {',f'nu, if {M}(10) {{ 1.0 }} else {{ view.lapse / lapse_star }}, |t| {{')
sub('flyby/src/shot.rs','let e = cross(n, scale(sun, -1.0));',f'let e = cross(n, scale(sun, if {M}(11) {{ 1.0 }} else {{ -1.0 }}));')
sub('flyby/src/session.rs','let turn = dt / self.shot.star.period_s',f'let turn = if {M}(12) {{ -1.0 }} else {{ 1.0 }} * dt / self.shot.star.period_s')
sub('ns-render/src/camera.rs','                c2 * c2.sqrt()\n',f'                if {M}(13) {{ c2 }} else {{ c2 * c2.sqrt() }}\n')
sub(D,'2.0 * q / (cos_t * d_b * d_b)',f'2.0 * q / (cos_t * d_b * if {M}(14) {{ 1.0 }} else {{ d_b }})')
sub(F,'px * pix * d * a.abs().max(dr), wt);',f'px * pix * d * a.abs().max(dr) * if {M}(15) {{ 0.0 }} else {{ 1.0 }}, wt);')
sub(D,'let lapse_star = (1.0 - optics.r_g_cm() / optics.star_radius_cm()).sqrt();\n    let g = d_b',f'let lapse_star = if {M}(16) {{ 1.0 }} else {{ (1.0 - optics.r_g_cm() / optics.star_radius_cm()).sqrt() }};\n    let g = d_b')
sub(D,'img.grid_residual = img.grid_residual.max(e);',f'img.grid_residual = if {M}(17) {{ 0.0 }} else {{ img.grid_residual.max(e) }};')
sub('flyby/src/sky.rs','s.flux_g as f32, s.sed as u16)',f's.flux_g as f32 * if {M}(18) {{ 2.0 }} else {{ 1.0 }}, s.sed as u16)')
sub(F,'fn doppler_range(cam: &Camera, view: &View) -> (f64, f64) {',f'fn doppler_range(cam: &Camera, view: &View) -> (f64, f64) {{\n    if {M}(19) {{ let (a, b) = doppler_range_(cam, view); return (a * 0.5, b * 2.0); }}\n    doppler_range_(cam, view)\n}}\nfn doppler_range_(cam: &Camera, view: &View) -> (f64, f64) {{')
sub('flyby/src/surface.rs','.powi(2).clamp(self.mu_min, 1.0 - 1e-12);',f'.powi(2).clamp(if {M}(20) {{ 0.02 }} else {{ self.mu_min }}, 1.0 - 1e-12);')
sub(F,'            let v = ray((x0 + i * BLOCK) as f64, (y0 + j * BLOCK) as f64, BLOCK as f64, false);',f'            let v = ray((x0 + i * BLOCK) as f64 + if {M}(21) {{ 8.0 }} else {{ 0.0 }}, (y0 + j * BLOCK) as f64, BLOCK as f64, false);')
sub('flyby/src/sky.rs','Ok(SkyModel { points, diffuse, sun_dir',f'Ok(SkyModel {{ points, diffuse: if {M}(22) {{ None }} else {{ diffuse }}, sun_dir')
