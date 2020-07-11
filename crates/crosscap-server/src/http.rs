//! Pure-Rust bounded HTTP/1.1 server with thread-pool concurrency cap,
//! request size limits, and static file serving for `web/`.

use std::io::{BufRead, BufReader, Read, Write};
use std::net::{TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::sync::{
    atomic::{AtomicUsize, Ordering},
    Arc,
};
use std::time::Duration;
use crosscap_types::{CrosscapError, Result};
use crate::handlers::dispatch_api;

/// Configuration for the live interactive lab server.
#[derive(Debug, Clone)]
pub struct ServerConfig {
    pub host: String,
    pub port: u16,
    pub web_root: PathBuf,
    pub max_concurrent_requests: usize,
    pub max_body_bytes: usize,
}

impl ServerConfig {
    pub fn new(port: u16, web_root: PathBuf) -> Self {
        Self {
            host: "127.0.0.1".into(),
            port,
            web_root,
            max_concurrent_requests: 8,
            max_body_bytes: 256 * 1024,
        }
    }
}

/// Start the blocking HTTP server until interrupted or max_requests reached (if Some).
pub fn serve_lab(config: ServerConfig, max_requests: Option<usize>) -> Result<()> {
    let addr = format!("{}:{}", config.host, config.port);
    let listener = TcpListener::bind(&addr)?;
    let active_workers = Arc::new(AtomicUsize::new(0));
    let web_root = Arc::new(config.web_root.clone());
    let mut handled = 0usize;

    eprintln!("Crosscap live lab listening on http://{addr}");

    for stream_res in listener.incoming() {
        let stream = match stream_res {
            Ok(s) => s,
            Err(e) => {
                eprintln!("accept error: {e}");
                continue;
            }
        };
        if active_workers.load(Ordering::SeqCst) >= config.max_concurrent_requests {
            let mut s = stream;
            let _ = write_http_response(
                &mut s,
                503,
                "application/json",
                br#"{"error":"server busy: concurrency limit reached"}"#,
            );
            continue;
        }
        let workers = Arc::clone(&active_workers);
        let root = Arc::clone(&web_root);
        let max_body = config.max_body_bytes;
        workers.fetch_add(1, Ordering::SeqCst);
        std::thread::spawn(move || {
            let _ = handle_connection(stream, &root, max_body);
            workers.fetch_sub(1, Ordering::SeqCst);
        });

        handled += 1;
        if let Some(limit) = max_requests {
            if handled >= limit {
                break;
            }
        }
    }
    Ok(())
}

fn handle_connection(mut stream: TcpStream, web_root: &Path, max_body: usize) -> Result<()> {
    stream.set_read_timeout(Some(Duration::from_secs(10)))?;
    stream.set_write_timeout(Some(Duration::from_secs(15)))?;

    let mut reader = BufReader::new(stream.try_clone()?);
    let mut request_line = String::new();
    if reader.read_line(&mut request_line)? == 0 {
        return Ok(());
    }
    let parts: Vec<&str> = request_line.trim_end().split_whitespace().collect();
    if parts.len() < 2 {
        return write_http_response(
            &mut stream,
            400,
            "application/json",
            br#"{"error":"malformed request line"}"#,
        );
    }
    let method = parts[0];
    let raw_target = parts[1];
    let path_only = raw_target.split('?').next().unwrap_or(raw_target);

    let mut content_length = 0usize;
    loop {
        let mut line = String::new();
        let n = reader.read_line(&mut line)?;
        if n == 0 || line == "\r\n" || line == "\n" {
            break;
        }
        if let Some((k, v)) = line.split_once(':') {
            if k.trim().eq_ignore_ascii_case("content-length") {
                content_length = v.trim().parse::<usize>().unwrap_or(0);
            }
        }
    }

    if content_length > max_body {
        return write_http_response(
            &mut stream,
            413,
            "application/json",
            br#"{"error":"request payload exceeds max_body_bytes"}"#,
        );
    }
    let mut body = vec![0u8; content_length];
    if content_length > 0 {
        reader.read_exact(&mut body)?;
    }

    if path_only.starts_with("/api/") {
        match dispatch_api(method, path_only, &body) {
            Ok((status, content_type, bytes)) => {
                write_http_response(&mut stream, status, &content_type, &bytes)
            }
            Err(err) => {
                let status = match err {
                    CrosscapError::InvalidParameter { .. }
                    | CrosscapError::DegenerateEmbedding { .. }
                    | CrosscapError::TopologicalDefect(_)
                    | CrosscapError::BudgetExceeded { .. } => 400,
                    _ => 500,
                };
                let payload = serde_json::to_vec(&serde_json::json!({
                    "error": err.to_string(),
                    "code": status
                }))
                .unwrap_or_else(|_| b"{}".to_vec());
                write_http_response(&mut stream, status, "application/json", &payload)
            }
        }
    } else {
        serve_static(&mut stream, web_root, path_only)
    }
}

fn serve_static(stream: &mut TcpStream, web_root: &Path, req_path: &str) -> Result<()> {
    let rel = if req_path == "/" || req_path.is_empty() {
        "index.html"
    } else {
        req_path.trim_start_matches('/')
    };
    if rel.contains("..") {
        return write_http_response(stream, 403, "text/plain", b"Forbidden");
    }
    let target = web_root.join(rel);
    if !target.is_file() {
        return write_http_response(stream, 404, "text/plain", b"Not Found");
    }
    let bytes = std::fs::read(&target)?;
    let mime = match target.extension().and_then(|e| e.to_str()) {
        Some("html") => "text/html; charset=utf-8",
        Some("css") => "text/css; charset=utf-8",
        Some("js") => "application/javascript; charset=utf-8",
        Some("svg") => "image/svg+xml",
        Some("json") => "application/json",
        _ => "application/octet-stream",
    };
    write_http_response(stream, 200, mime, &bytes)
}

fn write_http_response(
    stream: &mut TcpStream,
    status: u16,
    content_type: &str,
    body: &[u8],
) -> Result<()> {
    let reason = match status {
        200 => "OK",
        400 => "Bad Request",
        403 => "Forbidden",
        404 => "Not Found",
        413 => "Payload Too Large",
        503 => "Service Unavailable",
        _ => "Internal Server Error",
    };
    let header = format!(
        "HTTP/1.1 {status} {reason}\r\nContent-Type: {content_type}\r\nContent-Length: {}\r\nCache-Control: no-store\r\nAccess-Control-Allow-Origin: *\r\nConnection: close\r\n\r\n",
        body.len()
    );
    stream.write_all(header.as_bytes())?;
    stream.write_all(body)?;
    stream.flush()?;
    Ok(())
}
