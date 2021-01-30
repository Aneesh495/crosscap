//! Live bounded HTTP/1.1 REST and static-asset server for the Crosscap interactive lab.

pub mod analytics_api;
pub mod handlers;
pub mod handlers_ext;
pub mod http;

pub use http::{serve_lab, ServerConfig};
