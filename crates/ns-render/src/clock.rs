//! Proper time to video time (`pipeline.time-remapping`).
//!
//! The close passage lasts about a millisecond of camera proper time, the
//! approach from an unresolved star takes seconds. The map is
//!
//!   tau(s) = tau_0 sinh(k s),   s = video time from the periastron frame,
//!
//! strictly increasing, analytic, with the closed inverse
//! s = asinh(tau/tau_0)/k. Near periastron it is linear, which is constant slow
//! motion 1/(k tau_0); far away the distance grows by a constant factor per
//! second of video, so the star's apparent size changes at an even pace.

use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Clock {
    pub fps: f64,
    pub n_frames: usize,
    /// Width of the linear regime, s of proper time. Natural choice: r_p/v_p.
    pub tau0_s: f64,
    /// Proper time at the first and last video instants is -/+ tau_end.
    pub tau_end_s: f64,
}

/// What the display states on screen for each frame.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct FrameTime {
    pub index: usize,
    /// Video time of the frame centre from the start of the video, s.
    pub video_s: f64,
    /// Camera proper time from periastron, s.
    pub tau_s: f64,
    /// d(video time)/d(proper time): how much slower the video runs.
    pub slow_motion: f64,
}

impl Clock {
    #[track_caller]
    pub fn new(fps: f64, n_frames: usize, tau0_s: f64, tau_end_s: f64) -> Clock {
        assert!(fps > 0.0 && n_frames > 0, "need fps > 0 and frames, got {fps}, {n_frames}");
        assert!(tau0_s > 0.0 && tau_end_s > 0.0 && (tau_end_s / tau0_s).is_finite(), "need tau0, tau_end > 0, got {tau0_s}, {tau_end_s}");
        Clock { fps, n_frames, tau0_s, tau_end_s }
    }
    fn half(&self) -> f64 {
        0.5 * self.n_frames as f64 / self.fps
    }
    /// k, 1/s of video.
    pub fn rate(&self) -> f64 {
        (self.tau_end_s / self.tau0_s).asinh() / self.half()
    }
    /// Proper time at video time `v` measured from the start of the video.
    pub fn tau(&self, v: f64) -> f64 {
        self.tau0_s * (self.rate() * (v - self.half())).sinh()
    }
    /// The exact inverse of [`Clock::tau`].
    pub fn video(&self, tau: f64) -> f64 {
        (tau / self.tau0_s).asinh() / self.rate() + self.half()
    }
    pub fn slow_motion(&self, tau: f64) -> f64 {
        1.0 / (self.rate() * self.tau0_s.hypot(tau))
    }
    #[track_caller]
    pub fn frame(&self, index: usize) -> FrameTime {
        assert!(index < self.n_frames, "frame {index} of {}", self.n_frames);
        let video_s = (index as f64 + 0.5) / self.fps;
        let tau_s = self.tau(video_s);
        FrameTime { index, video_s, tau_s, slow_motion: self.slow_motion(tau_s) }
    }
}
