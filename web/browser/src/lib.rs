//! Stateless browser transport for the original numerical REST dispatch.
//! No socket, file server, arbitrary path or network side effect is invoked.
#[cfg(target_arch="wasm32")]
use wasm_bindgen::prelude::*;
use crosscap_server::handlers::dispatch_api;
use serde_json::json;

const ROUTES: &[&str] = &[
    "/api/geometry", "/api/topology", "/api/spectrum", "/api/heat-trace",
    "/api/determinant", "/api/worldsheet", "/api/ising", "/api/casimir",
    "/api/geodesics", "/api/hodge", "/api/pde", "/api/steklov",
    "/api/spectral-flow", "/api/cft", "/api/minimal-surface", "/api/wkb",
    "/api/sturm-liouville", "/api/parafermion", "/api/cardy-ishibashi",
    "/api/heat-invariants", "/api/export",
];

#[cfg_attr(target_arch="wasm32", wasm_bindgen)]
pub fn browser_dispatch(route:&str,payload:&str)->String {
    let result = (|| -> Result<String,String> {
        if !ROUTES.contains(&route) { return Err("Unknown numerical route.".into()); }
        if payload.len()>256*1024 {return Err("Payload exceeds 256 KiB.".into());}
        let (_,_,raw)=dispatch_api("POST",route,payload.as_bytes()).map_err(|e|e.to_string())?;
        String::from_utf8(raw).map_err(|e|e.to_string())
    })();
    // Embed the native serializer output directly. An intermediate JSON parse/serialize\n    // can change a binary64 value by one ULP, corrupting numerical evidence.\n    match result {Ok(value)=>format!("{{\"value\":{value}}}"),Err(error)=>json!({"error":error}).to_string()}
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;
    const MOBIUS:&str=r#"{"surface":"mobius","width":0.8,"length":8.0,"major_radius":1.5,"boundary_condition":"dirichlet","twist_sector":"untwisted","mode_index":1,"mass":0.1}"#;
    #[test]
    fn browser_routes_reuse_native_geometry_and_topology() {
        for route in ["/api/geometry","/api/topology","/api/spectrum","/api/heat-trace","/api/worldsheet"] {
            let (_,_,native)=dispatch_api("POST",route,MOBIUS.as_bytes()).unwrap();
            let expected=format!("{{\"value\":{}}}",String::from_utf8(native).unwrap());
            assert_eq!(browser_dispatch(route,MOBIUS), expected,"{route} native wire bytes");
        }
    }
    #[test]
    fn browser_rejects_unknown_routes_and_invalid_geometry() {
        for (route,payload) in [("/something",MOBIUS),("/api/geometry",r#"{"surface":"mobius","width":3.5,"length":8.0,"major_radius":1.0}"#)] {
            let result:Value=serde_json::from_str(&browser_dispatch(route,payload)).unwrap();
            assert!(result.get("error").is_some());
        }
    }
}
