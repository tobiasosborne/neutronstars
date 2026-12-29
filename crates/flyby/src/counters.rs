//! User-mode cycle and instruction counters of this process and the threads it
//! starts later, separately for each kind of core. On a busy machine wall and
//! CPU time say more about the neighbours than about the code; cycles do not.

use std::fs::File;
use std::io::Read;
use std::os::fd::FromRawFd;

/// First 72 bytes of `struct perf_event_attr` (PERF_ATTR_SIZE_VER1).
#[repr(C)]
#[derive(Default)]
struct Attr {
    kind: u32,
    size: u32,
    config: u64,
    sample_period: u64,
    sample_type: u64,
    read_format: u64,
    flags: u64,
    wakeup: u32,
    bp_type: u32,
    config1: u64,
    config2: u64,
}

unsafe extern "C" {
    fn syscall(n: i64, ...) -> i64;
}

pub struct Counters {
    /// (core kind, cycles, instructions)
    fds: Vec<(String, File, File)>,
}

/// Counts since `Counters::open`, by kind of core.
pub type Counts = Vec<(String, u64, u64)>;

impl Counters {
    /// Open before the worker threads start. None where the kernel offers no
    /// such counters (other CPUs, containers, restricted perf events).
    pub fn open() -> Option<Counters> {
        let mut fds = vec![];
        for pmu in ["cpu_core", "cpu_atom", "cpu"] {
            let Ok(t) = std::fs::read_to_string(format!("/sys/bus/event_source/devices/{pmu}/type")) else { continue };
            let t: u64 = t.trim().parse().ok()?;
            let open = |event: u64| {
                // inherit | exclude_kernel | exclude_hv; hardware event of this PMU.
                let a = Attr { size: 72, config: if pmu == "cpu" { event } else { t << 32 | event }, flags: 1 << 1 | 1 << 5 | 1 << 6, ..Attr::default() };
                // Safety: perf_event_open(attr, this process, any cpu, no group, close on exec).
                let fd = unsafe { syscall(298, &a as *const Attr, 0i32, -1i32, -1i32, 8u64) };
                (fd >= 0).then(|| unsafe { File::from_raw_fd(fd as i32) })
            };
            fds.push((pmu.trim_start_matches("cpu_").to_string(), open(0)?, open(1)?));
        }
        (!fds.is_empty()).then_some(Counters { fds })
    }
    pub fn read(&self) -> Counts {
        let get = |mut f: &File| {
            let mut v = [0u8; 8];
            f.read_exact(&mut v).expect("performance counter");
            u64::from_ne_bytes(v)
        };
        self.fds.iter().map(|(k, c, i)| (k.clone(), get(c), get(i))).collect()
    }
}
