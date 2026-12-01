// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

//! Diagnostic trace of refinement (investigation build only; on when MESHLOOM_TRACE names
//! a path prefix). Records, without changing any decision: the point cap and its terms,
//! per-queue time, pops and inserted points, a progress line about every 2 s, and every
//! inserted point (coordinates, kind, insertion radius, queue). Off: one thread-local
//! check per call.

use std::cell::RefCell;
use std::io::Write;
use std::time::Instant;

pub struct Tracer {
    t0: Instant,
    last: Instant,
    pub phase: usize,
    pub acc: [f64; 6],
    pub pops: [u64; 6],
    pub pts: [u64; 6],
    pub retries_out: u64,
    /// split_tet: cavities computed, their total and largest size, time in cavity + encroached_by,
    /// and those then rejected because the circumcentre encroaches a constraint
    pub cav_n: u64,
    pub cav_sum: u64,
    pub cav_max: u64,
    pub cav_time: f64,
    pub cav_rej: u64,
    pub cav_rej_sum: u64,
    prog: std::io::BufWriter<std::fs::File>,
    points: std::io::BufWriter<std::fs::File>,
}

thread_local! {
    static T: RefCell<Option<Tracer>> = const { RefCell::new(None) };
}

pub const PHASES: [&str; 6] = ["seg", "sub", "tet", "dih", "post", "init"];

pub fn start(header: &str) {
    let Some(p) = std::env::var_os("MESHLOOM_TRACE") else { return };
    let p = p.to_string_lossy().to_string();
    let mut prog = std::io::BufWriter::new(std::fs::File::create(format!("{p}.prog.txt")).unwrap());
    let points = std::io::BufWriter::new(std::fs::File::create(format!("{p}.points.bin")).unwrap());
    let epoch = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_secs_f64();
    writeln!(prog, "start epoch {epoch:.3} {header}").unwrap();
    prog.flush().unwrap();
    let now = Instant::now();
    T.with(|t| *t.borrow_mut() = Some(Tracer { t0: now, last: now, phase: 5, acc: [0.0; 6], pops: [0; 6], pts: [0; 6],
                                                retries_out: 0, cav_n: 0, cav_sum: 0, cav_max: 0, cav_time: 0.0,
                                                cav_rej: 0, cav_rej_sum: 0, prog, points }));
}

pub fn on() -> bool {
    T.with(|t| t.borrow().is_some())
}

pub fn with<R>(f: impl FnOnce(&mut Tracer) -> R) -> Option<R> {
    T.with(|t| t.borrow_mut().as_mut().map(f))
}

impl Tracer {
    pub fn elapsed(&self) -> f64 {
        self.t0.elapsed().as_secs_f64()
    }

    pub fn point(&mut self, x: [f64; 3], kind: u8, rins: f64) {
        let mut b = [0u8; 34];
        for i in 0..3 {
            b[8 * i..8 * i + 8].copy_from_slice(&x[i].to_le_bytes());
        }
        b[24..32].copy_from_slice(&rins.to_le_bytes());
        b[32] = kind;
        b[33] = self.phase as u8;
        self.points.write_all(&b).unwrap();
        self.pts[self.phase] += 1;
    }

    pub fn line(&mut self, tag: &str, body: &str) {
        let e = self.elapsed();
        let mut s = format!("{tag} t {e:.3}");
        for i in 0..6 {
            s += &format!(" {}:{:.3}/{}/{}", PHASES[i], self.acc[i], self.pops[i], self.pts[i]);
        }
        s += &format!(" retries_out {} cav_n {} cav_sum {} cav_max {} cav_time_ms {} cav_rej {} cav_rej_sum {} {body}",
                      self.retries_out, self.cav_n, self.cav_sum, self.cav_max, (self.cav_time * 1000.0) as u64,
                      self.cav_rej, self.cav_rej_sum);
        writeln!(self.prog, "{s}").unwrap();
        self.prog.flush().unwrap();
        self.points.flush().unwrap();
        self.last = Instant::now();
    }

    pub fn due(&self) -> bool {
        self.last.elapsed().as_secs_f64() >= 2.0
    }
}

pub fn finish(body: &str) {
    with(|t| t.line("end", body));
    T.with(|t| *t.borrow_mut() = None);
}
