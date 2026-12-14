use sculta_core::{boolean::has_self_intersections, MeshInvariants, Scene};
use sculta_lang::{eval_script, Dialect};

fn surface(script: &str, strict: bool) -> Scene {
    let mut scene = Scene::new();
    scene.strict_manifold = strict;
    let result = eval_script(&mut scene, Dialect::Pipe, script).expect("surface script");
    // Open mid-surfaces are retained in non-strict mode, but are never valid solids.
    assert_eq!(result.ok, strict, "{}", result.text);
    scene
}

#[test]
fn rational_quarter_cylinder_hits_radius_and_chord_target_without_splitting_straight_axis() {
    let script = |tol: f64| {
        format!(
            r#"panel = nurbs_surface([
        [(1,0,0), (1,1,0), (0,1,0)], [(1,0,2), (1,1,2), (0,1,2)]
    ], degree_u=2, degree_v=1, weights=[[1,sqrt(0.5),1],[1,sqrt(0.5),1]], tol={tol}, thickness=0)"#
        )
    };
    for tol in [0.02, 0.0005] {
        let scene = surface(&script(tol), false);
        let mesh = scene.get_part("panel").expect("quarter cylinder");
        for p in &mesh.verts {
            assert!((p.x.hypot(p.y) - 1.0).abs() < 1e-12);
            assert!(p.z == 0.0 || (p.z - 2.0).abs() < 1e-12);
        }
        let mut worst = 0.0_f64;
        for face in &mesh.faces {
            for i in 0..face.verts.len() {
                let a = mesh.verts[face.verts[i]];
                let b = mesh.verts[face.verts[(i + 1) % face.verts.len()]];
                let mid = a.lerp(b, 0.5);
                worst = worst.max(1.0 - mid.x.hypot(mid.y));
            }
        }
        assert!(worst <= tol && worst > tol / 5.0, "{worst} vs {tol}");
    }
}

#[test]
fn periodic_housing_has_only_two_rims_and_no_crossings() {
    let s = surface(include_str!("../../../examples/nurbs-housing.sculta"), true);
    let mesh = s.get_part("housing").expect("periodic housing");
    let inv = MeshInvariants::compute(mesh);
    assert!(inv.watertight && inv.non_manifold_edges == 0 && inv.boundary_edges == 0);
    assert_eq!(inv.genus, 1);
    assert!(!has_self_intersections(mesh));
}

#[test]
fn nonuniform_spans_are_preserved_on_both_axes() {
    let s = surface(
        r#"patch = nurbs_surface([[(i,j,0) for i in range(4)] for j in range(4)],
        degree_u=2, knots_u=[0,0,0,0.25,1,1,1],
        degree_v=2, knots_v=[2,2,2,5,6,6,6], thickness=0)"#,
        false,
    );
    let mesh = s.get_part("patch").expect("nonuniform patch");
    assert!(mesh
        .verts
        .iter()
        .any(|p| (p.x - 1.25).abs() < 1e-12 && (p.y - 1.75).abs() < 1e-12));
    assert_eq!(mesh.faces.len(), 4, "flat knot spans need no subdivisions");
}

#[test]
fn inflection_and_twisted_bilinear_cell_are_not_mistaken_for_planes() {
    let s = surface(
        r#"bend = nurbs_surface([[(0,0,0),(1,0,1),(2,0,-1),(3,0,0)],
        [(0,1,0),(1,1,1),(2,1,-1),(3,1,0)]], thickness=0, tol=0.005)
        saddle = nurbs_surface([[(0,0,0),(1,0,0)],[(0,1,0),(1,1,1)]], thickness=0, tol=0.01)"#,
        false,
    );
    let bend = s.get_part("bend").expect("bend");
    assert!(bend.aabb().max.z > 0.28 && bend.aabb().min.z < -0.28);
    let saddle = s.get_part("saddle").expect("saddle");
    assert!(saddle
        .verts
        .iter()
        .any(|p| p.x == 0.5 && p.y == 0.5 && p.z == 0.25));
}

#[test]
fn invalid_grids_and_over_budget_requests_leave_previous_solid_intact() {
    let mut s = surface("part = box(1,1,1)", true);
    for arg in [
        "degree_u=3",
        "degree_v=0",
        "tol=-1",
        "thickness=0",
        "weights=[[1,1],[1,1]]",
        "weights=[[1,0,1],[1,1,1]]",
        "knots_u=[0,0,0,1,1]",
        "knots_v=[0,1,0,1]",
        "knots_u=[0,0,0,1,1,1],wrap_u=true",
        "tol=0.000000000001",
    ] {
        let code = format!(
            "part = nurbs_surface([[(0,0,0),(1,0,1),(2,0,0)],[(0,1,0),(1,1,1),(2,1,0)]],{arg})"
        );
        assert!(eval_script(&mut s, Dialect::Pipe, &code).is_err(), "{arg}");
        assert_eq!(
            s.get_part("part").expect("original box").aabb().size().x,
            1.0
        );
    }
    let ragged = "part = nurbs_surface([[(0,0,0),(1,0,0)],[(0,1,0)]])";
    assert!(eval_script(&mut s, Dialect::Pipe, ragged).is_err());
}
