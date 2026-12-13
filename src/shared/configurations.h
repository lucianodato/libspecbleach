/*
libspecbleach - A spectral processing library

Copyright 2022 Luciano Dato <lucianodato@gmail.com>

This library is free software; you can redistribute it and/or
modify it under the terms of the GNU Lesser General Public
License as published by the Free Software Foundation; either
version 2.1 of the License, or (at your option) any later version.

This library is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
Lesser General Public License for more details.

You should have received a copy of the GNU Lesser General Public
License along with this library; if not, write to the Free Software
Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
*/

#ifndef SPECBLEACH_CONFIGURATIONS_H
#define SPECBLEACH_CONFIGURATIONS_H

#include "utils/spectral_utils.h"
#include <stdbool.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI (3.14159265358979323846)
#endif

#ifndef M_PIf
#define M_PIf (3.14159265358979323846F)
#endif

/* --------------------------------------------------------------------- */
/* Sections below follow the runtime signal pipeline: STFT front-end ->   */
/* noise estimation -> tonal/transient analysis -> NLM smoothing -> */
/* gain computation -> masking -> gain smoothing -> core plumbing.        */
/* --------------------------------------------------------------------- */

/* --------------------------------------------------------------------- */
/* 1. STFT front-end: frame/overlap/windowing and FFT sizing.             */
/* The 1D/2D smoothing choice lives in SpecbleachSmoothingMode, not here. */
/* --------------------------------------------------------------------- */

// STFT configurations
#define OVERLAP_FACTOR 4
#define INPUT_WINDOW_TYPE HANN_WINDOW
#define OUTPUT_WINDOW_TYPE HANN_WINDOW
// Low-latency mode geometry (SPECBLEACH_INIT_LOW_LATENCY): 8x overlap for
// 1.33 ms gain-update agility. Reported latency stays one frame: overlap
// never changes it.
#define LOW_LATENCY_OVERLAP_FACTOR 8

// FFT configuration: smallest PFFFT-valid size >= frame, frame centered,
// the rest zero-padded. Padding never affects latency (latency =
// frame_size + NLM look-ahead, constant across smoothing modes).
#define PADDING_CONFIGURATION PAD_TO_VALID_SIZE
#define ZEROPADDING_AMOUNT 0

// Spectral Type
#define SPECTRAL_TYPE POWER_SPECTRUM

/* --------------------------------------------------------------------- */
/* 2. Noise estimation: block counts, adaptive estimators, and profile    */
/* scaling.                                                              */
/* --------------------------------------------------------------------- */

// Noise Estimator Constants
#define MIN_NUMBER_OF_WINDOWS_NOISE_AVERAGED 5
#define NUMBER_OF_MEDIAN_SPECTRUM 25
#define NUMBER_OF_MEDIAN_SPECTRUM_MAX 64U
#define MEDIAN_WINDOW_MS (287.5F) // 25 frames * 11.5ms Lukin hop
#define MEDIAN_UPDATE_DECIMATION 8
#define MEDIAN_UPDATE_MS (92.0F) // 8 frames * 11.5ms Lukin hop
#define NOISE_ESTIMATION_INTERPOLATION_THRESHOLD (1e-9F)
#define NOISE_ESTIMATION_SMOOTHING_FACTOR (0.5F)
#define ADAPTIVE_NOISE_FLOOR_SMOOTHING (0.5F)
#define RAYLEIGH_NOISE_CV_REFERENCE (0.523F)
#define RAYLEIGH_CV_REFERENCE RAYLEIGH_NOISE_CV_REFERENCE
#define STANDARD_DEVIATION_MORPH_SCALE (2.0F)

// Adaptive Estimator
#define ESTIMATOR_SILENCE_THRESHOLD (1e-10F) // Roughly -100dB in power

// Martin (2001) Constants
#define MARTIN_SUBWIN_COUNT 8     // Number of sub-windows
#define MARTIN_SUBWIN_LEN 12      // Sub-window length (96/8)
#define MARTIN_SUBWIN_MS (138.0F) // 12 frames * 11.5ms Lukin hop
#define MARTIN_BIAS_CORR 1.5F // Conservative bias correction for min tracking
#define MARTIN_SMOOTH_ALPHA 0.8F // Baseline smoothing for PSD

// SPP-MMSE Estimator Constants
#define SPP_PRIOR_H1 (0.5F)      // P(H1) - Speech present prior
#define SPP_PRIOR_H0 (0.5F)      // P(H0) - Speech absent prior
#define SPP_FIXED_XI_H1 (31.62F) // Fixed a priori SNR (15 dB in linear)
#define SPP_ALPHA_POW (0.8F)     // Power spectrum smoothing factor
#define SPP_SMOOTH_SPP (0.9F)    // SPP smoothing for stagnation control
#define SPP_CURRENT_SPP (0.1F)   // Current SPP weighting for stagnation control
#define SPP_STAGNATION_CAP (0.99F) // Maximum SPP value to prevent locking

// Brandt (Trimmer Mean) Constants
#define BRANDT_DEFAULT_HISTORY_MS 5000.0f
#define BRANDT_DEFAULT_PERCENTILE 0.5f
#define BRANDT_MIN_CONFIDENCE                                                  \
  0.90f // Lowered from 0.98 for better learning speed
#define BRANDT_ESTIMATOR_BIAS_EPSILON                                          \
  (1e-6F) // Precision for bias correction calc
#define BRANDT_ESTIMATOR_MIN_HISTORY_FRAMES                                    \
  5U // Minimum frames for history-based tracking
#define BRANDT_ESTIMATOR_MIN_DURATION_MS                                       \
  (0.1F) // Safety floor for duration calcs
#define BRANDT_ESTIMATOR_STATS_UPDATE_INTERVAL_FRAMES 4U
#define BRANDT_ESTIMATOR_STATS_UPDATE_MS (46.0F) // 4 frames * 11.5ms Lukin hop

// Noise Profile Offset
#define NOISE_PROFILE_OFFSET_DEFAULT_DB 0.0f
#define NOISE_PROFILE_OFFSET_MIN_DB (-12.0F)
#define NOISE_PROFILE_OFFSET_MAX_DB (12.0F)

/* --------------------------------------------------------------------- */
/* 3. Tonal detection and reduction.                                      */
/* --------------------------------------------------------------------- */

// Tonal Detector Constants
#define PEAK_THRESHOLD 2.5f
#define MIN_PEAK_PROMINENCE                                                    \
  1e-7f // Minimum absolute prominence above background
#define TONAL_MEDIAN_FILTER_WINDOW                                             \
  15 // 15-bin frequency-domain median-filter window
#define TONAL_PEAK_MIN_SIGNIFICANCE                                            \
  0.08f // Minimum tonal mask value to report as peak
#define TONAL_PEAK_MIN_LOCAL_PROMINENCE                                        \
  0.01f // Minimum sharpness over immediate neighbors
#define TONAL_PEAK_MIN_WIDER_PROMINENCE                                        \
  0.0f // Minimum sharpness over wider neighborhood (k-2, k+2)
#define TONAL_PEAK_OCTAVE_DYNAMIC_RANGE_DB                                     \
  20.0f // Max dB below strongest peak within same octave band
#define TONAL_PEAK_MIN_OCTAVE_RELATIVE_POWER                                   \
  0.01f // Power ratio within octave (10^(-20/10))
#define TONAL_PEAK_GLOBAL_DYNAMIC_RANGE_DB                                     \
  40.0f // Max dB below global broadband peak energy
#define TONAL_PEAK_MIN_GLOBAL_RELATIVE_POWER                                   \
  1e-4f                              // Power ratio globally (10^(-40/10))
#define MAX_TONAL_PEAKS_REPORTED 32U // Maximum candidate peaks returned
#define TONAL_OCTAVE_LOWER_RATIO 0.7071f
#define TONAL_OCTAVE_UPPER_RATIO 1.4142f
#define TONAL_OCTAVE_MIN_WIDTH_BINS 8
#define TONAL_OCTAVE_FALLBACK_HALF_WIDTH 4
#define TONAL_PEAK_MIN_FREQ_HZ 20.0f
#define TONAL_PEAK_NYQUIST_SAFETY_FACTOR 0.48f
#define TONAL_DETECTOR_DEQUE_CAPACITY 4096U
#define TONAL_REDUCER_NEGLIGIBLE_NOISE_THRESHOLD (1e-12F)
#define ALPHA_MAX_TONAL (10.F)

// Tonal/broadband dual-path decoupling: the noise profile is split into a
// broadband floor N_bb (tonal peaks replaced by a morphological-opening
// envelope of the profile) and a tonal residual N_tonal = N - N_bb. All
// broadband suppression and gain smoothing run on N_bb only, while a parallel
// tonal gain path (second Wiener evaluation against N_tonal) supplies the
// narrowband notch; the final per-bin gain is min(broadband, tonal). This
// keeps the temporal/spatial smoothers' gain fields free of stationary tonal
// notches (they no longer carve or smear into neighbors), and the notch keeps
// its full depth in exchange.
// Morphological opening window: peaks narrower than this window are treated
// as tonal and lifted out of the broadband profile. Must comfortably cover
// the spacing of the strongest hum/buzz harmonic series (50/60 Hz).
#define TONAL_DETONE_WINDOW_HZ (150.0F)
#define TONAL_DETONE_MIN_BINS (4U)
#define TONAL_DETONE_MAX_BINS (16U)
// Softening pass on the extracted envelope (dupe of smooth_spectrum factor).
#define TONAL_DETONE_SMOOTHING (0.5F)
// One-pole stabilization of the tonal gain path (mask flicker rejection),
// frame-rate invariant (alpha = exp(-1/N) at any hop size).
#define TONAL_GAIN_STABILIZATION_HOPS 3U

// Measurement toggle (A/B test bed for the tonal decoupling): 1 = decoupled
// dual-path (tonal notch as a parallel gain path, smoothers see a broadband
// field only). 0 = legacy coupled path (tonal alpha boost applied inline to
// the single gain chain that the smoothen follow tonal carving included).
// Build the comparison variant with -DTONAL_DUAL_PATH=0.
#ifndef TONAL_DUAL_PATH
#define TONAL_DUAL_PATH 1
#endif

// Measurement toggle (A/B test bed for the transient relief rearrangement):
// 1 = the band-level transient alpha relief (alpha lerped toward ALPHA_MIN
// pre-gain) is instead applied as a parallel GAIN-domain blend after the
// base gain evaluation: g' = (1-pf)*g_base + pf*Wiener(alpha=ALPHA_MIN,
// same knee). Equal to legacy at full/no protection, differs at partial
// band weights where the Wiener curve is nonlinear in alpha (gain-domain
// relief is softer, never overshoots, and no longer mutates the shared
// alpha). 0 = legacy alpha-domain relief.
// Build the comparison variant with -DTRANSIENT_RELIEF_PARALLEL=0.
#ifndef TRANSIENT_RELIEF_PARALLEL
#define TRANSIENT_RELIEF_PARALLEL 1
#endif

// Transient Detector Constants
#define UPPER_LIMIT (5.F)
#define DEFAULT_TRANSIENT_THRESHOLD (2.F)
#define MIN_INNOVATION_ENERGY                                                  \
  1e-4F // Minimum clean energy threshold in band (~-40dB magnitude)
#define ONSET_RATIO_SENSITIVITY 0.25F // Innovation required for full weight
#define TRANSIENT_SMOOTH_ALPHA 0.8F   // Reference smoothing alpha
#define TRANSIENT_CLEAN_NOISE_SCALE                                            \
  2.0F // Noise over-subtraction factor for clean transient estimation
#define TRANSIENT_HOLD_SEC                                                     \
  0.20F // Band-mask decay hold after detection (covers decay tails)
#define TRANSIENT_BIN_EVIDENCE_EPS                                             \
  1e-9F // Denominator floor for per-bin transient evidence ratio

/* --------------------------------------------------------------------- */
/* 4. NLM 2D smoothing (Lukin Algorithm B) and transient protection. */
/* --------------------------------------------------------------------- */

// NLM (Lukin Algorithm B) Parameters
// Time geometry is fixed in ms and recomputed per frame size (see
// frame_rate_norm.h) so temporal smear stays constant across 23-93ms frames.
// Patch size follows Lukin & Todd AES123 (~46ms frame, 75% overlap,
// hop ~11.5ms: PATCH 8 == 92ms). Search context is past-heavy per the paper's
// [-16..+4] mapping (184ms past / 46ms future at the Lukin hop): this cuts
// NLM lookahead latency vs a symmetric context and favors post- over
// pre-echoes of noise. Paste follows the paper's 4x4 block (~80Hz freq
// stride, time resolution is one frame per NLM pass).
#define NLM_PATCH_SIZE 8U
#define NLM_PASTE_BLOCK_SIZE 8U
#define NLM_SEARCH_RANGE_FREQ 8U
#define NLM_SEARCH_RANGE_TIME_PAST 16U
#define NLM_SEARCH_RANGE_TIME_FUTURE 4U
#define NLM_PATCH_TIME_MS (92.0F)
#define NLM_SEARCH_PAST_MS (184.0F)
#define NLM_SEARCH_FUTURE_MS (46.0F)
#define NLM_SEARCH_FREQ_HZ (170.0F)
#define NLM_PASTE_FREQ_HZ (80.0F)
// DFTT post-NLM cleanup (Lukin & Todd AES123 S4.2): overlapping tiles of the
// SNR map undergo a 2D DFT; per-coefficient Wiener gain with the threshold
// set from the speckle residual between the noisy and the NLM-smoothed tile
// (white in the tile-DFT/quefrency domain). The NLM tile is the structure
// prior: comb/quefrency structure passes at ~1 by construction, isolated
// speckle absent from it is suppressed. Tiles are freq-elongated per the
// paper (DFTT_BLOCK_FREQ_HZ wide, hop = block / DFTT_FREQ_OVERLAP) with a
// past-only time span of DFTT_TIME_MS so no extra latency is introduced and
// the analysis stays invariant across frame sizes.
#define DFTT_BLOCK_FREQ_HZ (690.0F)
#define DFTT_MIN_BLOCK_FREQ (8U)
#define DFTT_MAX_BLOCK_FREQ (32U)
#define DFTT_TIME_MS (184.0F)
#define DFTT_MIN_TIME_FRAMES (4U)
#define DFTT_MAX_TIME_FRAMES (16U)
#define DFTT_FREQ_OVERLAP (4U)
#define DFTT_SILENCE_EPS (1e-9F)
#define DFTT_KILL_K 12.0F
// Wiener threshold as a multiple of the tile's white speckle power
// (sigma2); runtime-tunable via dftt_strength (reduction-depth coupling).
// Tuned on the kill<->damage frontier (effective kill = KILL_K * strength):
// 32 keeps only the >18 dB skeleton (max flicker suppression, heavy SD
// damage); 12 keeps ~12 dB structure with flicker improvement ~15% (gate:
// 10%). Lower admits speckle, higher strips harmonics — measure both axes
// before touching.
#define DFTT_STRENGTH_MAX (4.0F)
// Vectorized-distance patch ceiling (matches the frame_rate_norm.h fallback
// clamp 4..16) and pointer-cache halo (half of the ceiling each side).
#define NLM_MAX_PATCH_FRAMES 16U
#define NLM_HALO_FRAMES 8U
// Reference hops: legacy 50ms-frame tuning anchor (12.5ms hop) for tau
// conversion of per-frame IIRs; Lukin hop (~11.5ms) for NLM geometry.
#define LEGACY_REF_HOP_SEC (0.0125F)
#define LUKIN_REF_HOP_SEC (0.0115F)
#define NLM_DEFAULT_H_PARAMETER 1.0F
#define NLM_MAX_H_PARAMETER 5.0F
#define NLM_MIN_WEIGHT 1e-10F
#define NLM_SNR_NOISE_FLOOR_MIN 1e-9F
#define NLM_DISTANCE_THRESHOLD_MULTIPLIER 4.0F
#define NLM_NUM_THREADS_DEFAULT 4U
#define NLM_MAX_THREADS 16U

// BM3D-lite (1-pass collaborative filter): reuses the NLM search geometry and
// latency so mode switches stay instant and the reported look-ahead never
// changes. Block-match groups of similar patches, hard-thresholds the stack
// residuals, then collaboratively averages.
#define BM3D_STACK_MAX 8U
#define BM3D_THRESHOLD_K 3.0F
// Match admission gate in h^2 units (SSD below this enters the group stack).
// BM3D-specific so the collaborative shrink can admit stricter/looser
// patches than NLM averaging. Default mirrors NLM.
#define BM3D_DISTANCE_THRESHOLD_MULTIPLIER 4.0F
// SNR-confidence crossover (linear SNR-map units, ~+6 dB above the noise
// floor): 2D-smoothed maps (NLM, BM3D) are blended back against the raw bin
// with steep 4th-power weighting raw_w = e^4/(e^4+crossover^4) driven by the
// smoothed estimate e itself — instantaneous noise spikes must not buy raw
// passthrough, or gap suppression regresses. Strong harmonics keep their
// raw value; the noise floor stays fully smoothed. Shared by the map
// smoothers; applied once at engine level on the aligned delayed map.
// DFTT-refined output is exempt (its flicker-suppression contract needs
// those bins smoothed).
#define SMOOTHING_CONFIDENCE_SNR 2.0F
#define BM3D_DEFAULT_H_PARAMETER NLM_DEFAULT_H_PARAMETER
#define BM3D_MAX_H_PARAMETER NLM_MAX_H_PARAMETER

// Neighborhood weighting ("reduction blend"): the gain statistic of each bin
// is partly replaced by a separable neighborhood average of the power frames
// (time radius in hops, symmetric Hann kernel on both axes). Wider kernels
// trade single-bin spectral precision for band-wide gating behavior, which
// suppresses musical noise at the cost of residual gaps after loud sections.
// The future side of the time axis is clamped to the common 2D look-ahead;
// in the causal low-latency mode only the current frame is available
// (frequency-only degradations, no extra latency).
#define REDUCTION_BLEND_MAX 1.0F
#define NEIGHBOR_KERNEL_TAPS 5U // odd: center + halo each side
#define NEIGHBOR_KERNEL_HALO ((NEIGHBOR_KERNEL_TAPS - 1U) / 2U)
// Erb-scaled frequency halo: radius grows with center frequency so the
// averaging half-width tracks (half of) the critical band, i.e. narrow
// where hearing is fine-grained and wide where it is not. Clamped so the
// kernel stays a local neighborhood at both extremes.
#define NEIGHBOR_FREQ_HALO_MIN 2U
#define NEIGHBOR_FREQ_HALO_MAX 8U
#define NEIGHBOR_ERB_ROOT_HZ (24.7F)
#define NEIGHBOR_ERB_PER_KHZ (4.37F)
#define NEIGHBOR_ERB_HALO_SHARE (0.5F)
// Symmetric Hann shaped kernel, sums to 1.0 (shared by both axes)
#define NEIGHBOR_KERNEL_W                                                      \
  { 0.0625F, 0.25F, 0.375F, 0.25F, 0.0625F }

// Must be >= search_time_past + search_time_future + patch_size for NLM caching
// Using power-of-two (64U) for efficient modulo wrap-around and future headroom
#define DELAY_BUFFER_FRAMES 64U

#define HPSS_SLIDING_ITERATIONS 3U
#define HPSS_SLIDING_SMOOTH_FACTOR 0.50F

/* --------------------------------------------------------------------- */
/* 5. Gain computation: spectral subtraction exponents and                */
/* oversubtraction limits.                                                */
/* --------------------------------------------------------------------- */

// Gain Estimators
#define GSS_EXPONENT                                                           \
  2.0F // 2 Power Subtraction / 1 Magnitude Subtraction / 0.5 Spectral
       // Subtraction

// Oversubtraction criteria
#define ALPHA_MAX (4.F)
#define ALPHA_MIN (1.F)
#define DEFAULT_OVERSUBTRACTION (ALPHA_MIN)
#define DEFAULT_UNDERSUBTRACTION (0.01F)
#define SUPPRESSION_LOWER_SNR_DB (-5.0F)
#define SUPPRESSION_HIGHER_SNR_DB (20.0F)

/* --------------------------------------------------------------------- */
/* 6. Masking and psychoacoustics.                                        */
/* --------------------------------------------------------------------- */

// Noise Scaling strategy
#define CRITICAL_BANDS_TYPE BARK_SCALE
#define GAIN_ESTIMATION_TYPE WIENER

// Masking decomposition: the estimator's temporal layer (forward masking
// persistence + backward masking off the lookahead frame, integrated by
// power-law with the frequency threshold) owns ALL threshold dynamics.
// Use false only to benchmark the frame-local (frequency-only) model.
#define USE_TEMPORAL_MASKING_DEFAULT true

// Absolute hearing thresholds
#define REFERENCE_SINE_WAVE_FREQ (1000.F)
#define REFERENCE_LEVEL (90.F)
#define SINE_AMPLITUDE (1.F)

// Johnston Psychoacoustic Model (1988)
#define DB_FS_TO_SPL_REF 96.0F    // 0dBFS -> 96dB SPL reference level
#define POWER_LAW_EXPONENT (0.6F) // Johnston power-law integration exponent

// Default Additivity Exponents
#define SPECTRAL_ADDITIVITY_EXPONENT_STANDARD (1.0F) // Pure Johnston
#define SPECTRAL_ADDITIVITY_EXPONENT_PEAQ (0.4F)     // Advanced precision

// Schroeder spreading function constants
#define S_MIN_UPWARD (5.0F)  // Minimum upward spreading slope (dB/Bark)
#define S_MAX_UPWARD (15.0F) // Maximum upward spreading slope (dB/Bark)
#define S_DOWNWARD (25.0F)   // Constant downward spreading slope (dB/Bark)

// Threshold Offsets (NMT = Noise-Masking-Tone, TMN = Tone-Masking-Noise)
#define NMT_OFFSET_DB (6.0F)    // Standard offset for NMT
#define TMN_OFFSET_BASE (14.5F) // Base offset for TMN (Bark-dependent)

// Johnston SFM (Spectral Flatness Measure) constants
#define SFM_MIN_DB (-60.0F) // Minimum expected SFM (highly tonal)
#define SFM_MAX_DB (0.0F)   // Maximum expected SFM (random noise)
// Temporal Masking Constants (seconds; the _SEC suffix is load-bearing:
// hop_sec is seconds, so decays are expf(-hop_sec / tau_sec))
// Frequency-dependent forward masking (Low: 100ms, High: 25ms)
#define FORWARD_MASKING_TAU_LOW_SEC (0.070F)  // 70ms decay for low frequencies
#define FORWARD_MASKING_TAU_HIGH_SEC (0.018F) // 18ms decay for high frequencies
#define BACKWARD_MASKING_TAU_SEC (0.010F)     // 10ms decay for pre-masking

// Schroeder Slope Adaptation Constants
#define S_LEVEL_REF_DB 40.0F // Reference level for slope adaptation (dB SPL)
#define S_SLOPE_FACTOR 0.2F  // Slope broadening factor per dB

// Veto Parameters (psychoacoustic audibility floor: depth-lerped relief stops
// suppression where the residual would fall below the masking threshold —
// deeper carving there is imperceptible and only breeds musical noise)
#define MASKING_VETO_USE_ABSOLUTE_THRESHOLD (true)
#define MASKING_VETO_SMOOTHING 0.5F // Stabilization alpha for clean signal
#define MASKING_VETO_NOISE_GATE                                                \
  1.5F // Noise floor multiplier for clean signal estimation (gates noise
       // variance)
#define MASKING_VETO_FLOOR_SMOOTH_SEC                                          \
  (0.025F) // Mapper regularization, not psychoacoustics: symmetric one-pole
           // stabilizing the audibility floor target against per-frame
           // masker/lookahead fluctuations (musical noise). Psychoacoustic
           // persistence in time belongs to the model's temporal layer.
// No temporal attack/release here: the floor reports the masking threshold
// as the model computes it, and the model's temporal masking layer (see
// USE_TEMPORAL_MASKING_DEFAULT) carries all threshold persistence.
#define MASKING_VETO_RELIEF_CEILING                                            \
  (0.30F) // Maximum relief under a live or incoming masker: suppression
          // never drops below ~-10dB. The masking model shapes the NMR
          // mapping, it never overrides the reduction the user asked for
          // (the legacy veto anchored at alpha = 1.0, never gain = 1.0)
#define MASKING_VETO_PERSISTENCE_RELIEF_CEILING                                \
  (0.30F) // Maximum relief held ONLY by the temporal claim (no live or
          // incoming masker this frame): a weak persistence floor keeps
          // low-level gap detail inaudible-but-present while the claim
          // decays per the model's forward/backward law. The floors are
          // tared equal so gap-tail relief is never outrun by live relief
#define MASKING_VETO_RELIEF_RANGE_DB                                           \
  (20.0F) // Audible-noise fadeout: relief fades to zero over this NMR span
#define MASKING_VETO_MASKER_MIN_RATIO                                          \
  (2.0F) // Relief prerequisite: estimated-masker energy must exceed the
         // band noise estimate (biased noise estimators otherwise leave a
         // phantom "masker" that keeps relief alive in noise-only sections)
#define MASKING_VETO_PERSISTENCE_RATIO                                         \
  (256.0F) // Persistence relief needs stronger evidence than a live masker:
           // the model claims masking from this band's own recent/incoming
           // maskers only, and relief held on that claim alone must fire well
           // clear of the noise-estimator bias margin

/* --------------------------------------------------------------------- */
/* 7. Gain smoothing envelopes and runtime smoothing-mode crossfade.      */
/* --------------------------------------------------------------------- */

// Sub-band gate dynamics: attack is fixed fast (no user attack control), the
// release is slider-driven over a p^2-shaped curve (long release times reduce
// musical noise, but may soften transients or tails after a signal decays).
#define GAIN_SMOOTHING_MIN_RELEASE_SEC (0.010F)
#define GAIN_SMOOTHING_MAX_RELEASE_SEC (0.500F)
#define GAIN_SMOOTHING_FIXED_ATTACK_SEC (0.001F)
#define GAIN_SMOOTHING_CURVE_EXPONENT (2.0F)
// Release slider cap for the temporal gain smoother (p^2 curve: 0.4 ~=
// 88 ms max release). Past this, longer releases freeze gains high after
// offsets on gappy material and suppression collapses faster than any
// musical-noise benefit accrues; the slider top still adds spectral passes.
#define GAIN_SMOOTHING_RELEASE_P_CAP (0.40F)

// Base soft knee of the Wiener subtraction curve (in units of noise power):
// lifts the numerator by knee*noise so bins slightly below the oversubtraction
// threshold keep a small positive gain instead of an abrupt cut (finite slope
// at the floor crossing; more forgiving for low-level signal details at the
// cost of a slightly shallower reduction). 0.0 = plain subtraction curve.
#define GAIN_WIENER_KNEE (0.15F)

// Signal-dependent knee widening: bins decaying from recent signal presence
// (stabilized energy above the current raw hop, normalized by the noise power)
// get up to GAIN_KNEE_DECAY_BOOST extra knee width once the decay evidence
// reaches GAIN_KNEE_DECAY_RANGE, forgiving weak component tails instead of
// cutting them. Steady or rising bins keep the base knee.
#define GAIN_KNEE_DECAY_BOOST (0.30F)
#define GAIN_KNEE_DECAY_RANGE (1.0F)

// Pre-subtraction magnitude stabilization ("time smoothing of the signal
// spectrum"): fixed light one-pole with tau = N hops, frame-rate invariant by
// construction (alpha = exp(-1/N) at any hop size).
#define SPECTRAL_STABILIZATION_HOPS 3U

/* Adaptive release shaping (per-band closing edge):
 * When a band's recent-energy envelope far exceeds its current energy, the
 * signal in that band has ended (evidence robust to per-bin noise
 * fluctuations) and its bins close fast to avoid ghosting the signal's
 * spectral shape onto the residual noise. Otherwise the full slider release
 * applies, keeping the anti-chirp protection in noise-only stretches. */
#define RELEASE_SHAPING_FAST_SEC (0.020F) // Fast close tau (echo prevention)
#define RELEASE_SHAPING_ENVELOPE_RELEASE_SEC (0.075F) // Recent-energy memory
// Envelope attack in hops (alpha = exp(-hops), frame-rate invariant)
#define RELEASE_SHAPING_ATTACK_HOPS (1.0F)
#define RELEASE_SHAPING_GAP_ONSET_DB (6.0F) // Gap where fast close begins
#define RELEASE_SHAPING_GAP_RANGE_DB (9.0F) // Gap span to full fast close
#define RELEASE_SHAPING_SCALE_STEPS 16U     // Alpha LUT quantization

// Duration of the internal crossfade when switching smoothing modes at runtime
#define SMOOTHING_TRANSITION_SECONDS (0.030F)
#define SMOOTHING_TRANSITION_MIN_FRAMES 4U

/* --------------------------------------------------------------- */
/* ------------------- LIVE (multiband gate) ------------------- */
// Zero-latency 64-band Bark-spaced time-domain multiband gate (RX
// Voice-style): causal biquad bank, per-band envelope + adaptive floor,
// no worker thread, no FFT in the audio path.
/* 64 Bark-spaced analysis/control bands (RX Voice uses 64). */
#define LIVE_NUM_BANDS 64U
/* Analysis biquads cascaded per band. Each stage is widened by
 * 1/sqrt(2^(1/N)-1) so the N-stage cascade keeps the single-stage
 * -3 dB bandwidth (per band, from its Bark slot) while its skirts
 * steepen. Without the steep skirts a sustained tone leaks into bands
 * octaves away and holds their gates open: a 1 kHz tone left 6-13 dB of
 * reduction across the spectrum with one stage, 41-42 dB with four.
 * Deeper cascades measured no further gain. */
#define LIVE_ANALYSIS_STAGES 4U
#define LIVE_ANALYSIS_Q_WIDEN (0.43502049F)
/* Analysis bandwidth as a multiple of the band spacing. Wide on purpose:
 * a strong tone leaks into its neighbours, and that leaked envelope opens
 * the masking halo that keeps the tone intact through the synthesis
 * cascade (0.5x spacing measured -10 dB of tone dulling at R40 against
 * -4.6 dB here, with the same noise reduction). */
#define LIVE_ANALYSIS_OVERLAP (2.4F)
/* Synthesis (cut) sections are narrower than the analysis bands: a closed
 * section must not dull a nearby open tone. The per-band depth exponent
 * (LIVE_PEAK_REF_CUT_DB) self-calibrates so narrower sections keep the
 * commanded closed-gate depth. */
#define LIVE_BAND_OVERLAP (1.4F)
#define LIVE_BAND_Q_MIN (0.5F) // widest LF bands (stability, no ringing)
/* A peaking biquad below Q ~1 is a shelf, so a closed 34 Hz section cut
 * -4 dB an octave and a half up (-19 dB total on an open 300 Hz tone). */
#define LIVE_SYNTH_Q_MIN (1.5F)
#define LIVE_BAND_Q_MAX (24) // stability cap; not reached by the 64-band design
#define LIVE_MIN_GAIN_DB (-40.0F)    // default attenuation floor G_min
#define LIVE_ENV_ATTACK_SEC (0.002F) // envelope follower attack (dialogue-fast)
#define LIVE_ENV_RELEASE_SEC (0.030F) // envelope follower release
/* Power-SNR smoothing (DD prior): opening is SLOW (nicks onsets
 * like RX instead of pumping through them) and closing is FAST
 * (no hangover bridging gaps). Asymmetric by measurement: slow
 * symmetric smoothing hung 150 ms of openness across gaps (hotter
 * onsets, worse bodies); the old symmetric 50 ms is kept as the
 * HF clamp ceiling. */
#define LIVE_SNR_SMOOTH_SEC (0.050F)
#define LIVE_SNR_ATTACK_SEC (0.150F)
#define LIVE_SNR_RELEASE_SEC (0.025F)
#define LIVE_SNR_ATTACK_HF_MIN_SEC (0.008F)
#define LIVE_HF_ATK_TRACK (0.00525F)

#define LIVE_NOISE_TRACK_SEC                                                   \
  (0.5F) /* symmetric floor tracker: asym up/down coefficients bias the        \
            converged floor below its mean (median-of-regimes balance on a     \
            skewed power distribution), forcing the Threshold up */
#define LIVE_GATE_ATTACK_DEFAULT_SEC (0.005F)  // gate opening speed (de-click)
#define LIVE_GATE_ATTACK_MIN_SEC (0.0001F)     // fastest gate attack
#define LIVE_GATE_ATTACK_MAX_SEC (0.500F)      // slowest gate attack
#define LIVE_GATE_RELEASE_DEFAULT_SEC (0.100F) // gate closing speed
/* NOTE: a broadband transient bypass (LIVE_ONSET_*) lived here and
 * was removed: the impulse probe showed ~100 ms noise pumps after
 * every attack while RX stays shut. Per-band decisions only. */
#define LIVE_GATE_RELEASE_MIN_SEC (0.010F) // fastest gate release
#define LIVE_GATE_RELEASE_MAX_SEC (2.000F) // slowest gate release
#define LIVE_THRESHOLD_DB_MIN                                                  \
  (-12.0F) // gate threshold offset, like full denoiser
#define LIVE_THRESHOLD_DB_MAX                                                  \
  (12.0F) // gate threshold offset, like full denoiser
#define LIVE_THRESHOLD_DB_DEFAULT (0.0F) // unity threshold multiplier
#define LIVE_GATE_KNEE_MIN_DB (0.0F)     // hard gate
#define LIVE_GATE_KNEE_MAX_DB (12.0F)    // widest soft knee
#define LIVE_GATE_KNEE_DEFAULT_DB (0.0F) // soft-knee width below threshold
/* Knee widens the gain-law anchor (see LIVE_GATE_RLO_MULT): 0 dB
 * leaves the anchor at the Threshold, 12 dB pushes it 4x further up
 * the SNR axis, so the full cut holds to a higher SNR before it starts
 * relaxing. */
#define LIVE_GATE_OPEN_RATIO (4.0F)
/* Gain-law anchor: the SNR (band power / learned floor) at which the
 * gain stops being the Reduction slider's full cut and starts
 * relaxing. Nu = lsnr / anchor drives
 *
 *     cut_dB = Reduction_dB * nu^(-LIVE_GAIN_TAIL_EXP)
 *
 * so nu = 1 -> exactly the slider marking and nu -> 0 -> the floor.
 * Threshold multiplies it (raise Threshold = cut harder), Knee widens
 * it, and this constant is the base margin.
 *
 * Base is 4.0 (6 dB SNR): the learned floor is by construction where
 * noise sits, so that is where the full cut belongs. The old 16.0 was
 * wrong - at 16 every band under 12 dB SNR clamps to the full cut,
 * which is what ate the low-frequency speech in the delta. */
#define LIVE_GATE_RLO_MULT (4.0F)
/* Lowband anchor lift: black-box A/B shows RX holding low gates shut
 * where ours leaks (case_20 body band1 -13.6 vs -11.4; 120 Hz tone +
 * fan-noise bed -10.4 vs -5.4; pulsed same-RMS identical to steady,
 * so no modulation keying - just a hotter low anchor). RX's low
 * threshold node maps to the same foot (static node1 sweep moves
 * analysis bands 1 fully + 2 partially). A global +6 dB Threshold
 * nails band1 exactly (-13.4) but overshoots bands 2/5/8, hence the
 * lift lives only in the lows: full below FULL_HZ, log-taper to none
 * at TOP_HZ. 4 dB compromises slope-sitters (case_18 b1 +0.6 -> -3.3
 * at 6 dB): 8-voice driver corpus body distance-to-RX 1.01 -> 0.84
 * with probe bit-identical (floor untouched). Power-domain ratio
 * (threshold_mult is amplitude). */
#define LIVE_LOW_LIFT_DB (4.0F)
#define LIVE_LOW_LIFT_FULL_HZ (90.0F)
#define LIVE_LOW_LIFT_TOP_HZ (250.0F)
#define LIVE_LIFT_TRACK_DB (-0.40F)
/* Lift shrinks as the slider deepens (buried voice lows open
 * relatively earlier at deep settings): -0.40 dB of lift per dB of
 * Reduction above the 12 dB reference (interpolated: +0.25 lands
 * R20 body lows -20.6, -0.75 lands -12.6, RX sits -15.5). Zero at R12 by
 * construction, so the tuned 12 dB match is untouched. */
/* Anchor rides DOWN as the Reduction slider goes up: black-box tone
 * sweeps (1 kHz, +8 dB of knob) move cut by only x1.1 at fixed tone
 * level while the noise floor takes the full knob, i.e. loud-signal
 * cut stays ~fixed (RX clean voice deletion barely moves: lows
 * -13.0 -> -14.4, mids flat; ours tracked the knob 1:1: clean lows
 * -11.1 -> -21.1, onsets p10 -9.8 -> -17.3). Fitted: anchor power
 * ratio ~0.73 per +8 dB = cbrt of the linear-gain ratio, so the
 * release curve opens relatively earlier as the floor deepens.
 * Reference = 12 dB, the long-tuned default: factor is exactly 1.0
 * there, so 12 dB behavior is unchanged. Power-domain ratio against
 * the linear gain floor. */
#define LIVE_ANCHOR_REF_DB (12.0F)
#define LIVE_ANCHOR_REF_LIN (0.25118864F) /* 10^(-12/20) */
#define LIVE_ANCHOR_TRACK_EXP (0.75F)
/* The R-tracked anchor must never fall under the learned floor: below 1
 * a band sitting at its own noise floor counts as above the anchor and
 * reopens, so deep settings stopped denoising (R40 noise-only residual
 * measured ~20 dB against a -40 dB command). */
#define LIVE_ANCHOR_MIN (1.0F)
/* Voice-gated HF hold: dB of extra HF anchor per dB of Reduction
 * above the 12 dB reference, applied only while the lowband voice
 * gate fires. Fitted: +4 dB at R20 with the R-tracked HF tail below
 * (per-bin openness 27.5 vs 26.3%, p90 -6.1 vs -7.0, mean -14.2 vs
 * -13.6; R12 clamped at 0 so the tuned match is untouched). */
#define LIVE_HF_TRACK_DB (0.5F)
/* Roll-off rate of the cut: cut_dB = Reduction_dB * nu^(-a), where nu
 * is the band's SNR relative to the anchor. The cut halves every
 * 3.01/a dB of SNR (a = 0.31 -> 9.7 dB, a = 0.8 -> 3.8 dB, a = 1.0 ->
 * 3.0 dB).
 *
 * THIS EXPONENT IS WHAT DECIDES HOW MUCH SPEECH THE SLIDER COSTS.
 * cut_dB is a plain multiple of the slider at EVERY nu, so whatever
 * fraction of the slider a band pays, raising the slider multiplies
 * that band's loss. Only this tail separates a noise band (nu ~ 1,
 * where the full cut belongs) from a speech band (nu ~ 27 on this
 * material), and a shallow tail cannot: at a = 0.31 a band 10 dB above
 * the anchor still paid 0.49 x slider and one 20 dB above paid 0.24 x
 * slider, so speech loss scaled with the knob with no ceiling.
 *
 * Measured with speech_cost.py. Its `gain` column feeds the engine
 * clean speech ALONE - nothing there is noise, so every dB measured is
 * deletion - and `sel` is the delta's selectivity on the real mix,
 * dNoise(re. noise) - dSpeech(re. clean), where higher is better.
 * Cells are gain at red12 / gain at red30, then sel at red12 / red30,
 * with pause (noise left in pauses) and spRed (noise removed under
 * speech) at red12:
 *   a=0.31  -3.9 / -10.5    5.9 /  2.7   pause -11.5  spRed -10.5
 *   a=0.6   -2.0 /  -6.1    9.8 /  5.6   pause -10.5  spRed  -8.9
 *   a=0.8   -1.5 /  -4.8   11.4 /  6.9   pause -10.1  spRed  -8.1
 *   a=1.0   -1.2 /  -4.0   12.5 /  8.0   pause  -9.7  spRed  -7.5
 * probe (held-out noise-only) is -12.9 at every a and every slider:
 * noise-only bands sit at nu <= 1, so the floor is untouched by this.
 * 0.8 is the knee - 1.0 buys a further 0.3 dB of speech for another
 * 0.4 dB of pause leak - and it is what stops the knob damaging
 * speech: raising Reduction 12 -> 30 cost 6.6 dB of speech at 0.31
 * (-3.9 -> -10.5) and costs 3.3 dB at 0.8 (-1.5 -> -4.8), while in the
 * delta at red30 it removes the same noise (dNoise -0.4 vs -0.3) with
 * speech inside the delta falling from 50 % to 18 % of clean energy.
 *
 * 0.6 (black-box A/B vs RX 10 Voice De-noise, 8-voice corpus):
 * body distance-to-RX 1.52 -> 0.99 for +0.5 dB of clean-speech cost
 * (-1.17 -> -1.65 dB broadband on case_20); probe untouched. A
 * hold-then-decay fit to RX's published tone sweep (hold 1.5x, decay
 * 0.31, matching every sweep point within 0.4 dB) was also tried and
 * reverted: static-curve fit does not transfer to dynamic speech
 * (corpus body 0.99 -> 2.23, clean -1.01 -> -3.70). */
#define LIVE_GAIN_TAIL_EXP (0.6F)
#define LIVE_HF_TAIL_TRACK (0.0375F)
/* Power-subtraction over-subtraction (Berouti-style, SNR-adaptive):
 * aggressive at low SNR, unity when clean. */
#define LIVE_SS_ALPHA_HI (4.75F)
#define LIVE_SS_SNR_LO_DB (-5.0F)
#define LIVE_SS_SNR_HI_DB (20.0F)
/* Voice-gated HF residual follower: black-box A/B shows RX holding
 * HF cut through speech (uniform ~-9 dB/frame Italian body) while
 * leaving stationary hiss open (probe ~0 dB) - impossible for any
 * static frozen curve, which fits either the probe or the body but
 * never both. So under the frozen floor runs a slow voice-keyed
 * follower: lowband power clearly above its frozen floor means voice
 * is present, and HF bands then follow HF power up fast and relax
 * back slowly. Dense speech pins it shut; phrase gaps release it;
 * noise-only stretches never engage it (probe untouched). Measured
 * (8-voice corpus, driver): body distance-to-RX 0.99 -> 0.83 with
 * probe unchanged at 1.26, for +0.5 dB of clean-speech cost; minima
 * tracking (fast down 0.1 s, slow up 3.0 s) estimates hiss under
 * sibilance where mean-tracking overshot body HF by 3.6 dB. */
#define LIVE_FOLLOW_VOICE_HZ (800.0F)  /* voiceband top for the gate */
#define LIVE_FOLLOW_HF_HZ (9000.0F)    /* follower acts at/above here */
#define LIVE_FOLLOW_RATIO (4.0F)       /* lowband power/floor = voice */
#define LIVE_FOLLOW_MIDRATIO (2.0F)    /* midband harmonic richness gate */
#define LIVE_FOLLOW_DOWN_SEC (0.1F)    /* fall to hiss minima under voice */
#define LIVE_FOLLOW_UP_SEC (3.0F)      /* climb back above sibilance */
#define LIVE_FOLLOW_RELEASE_SEC (1.5F) /* relax back after */
/* Cascade sections whose commanded gain exceeds this are skipped */
#define LIVE_PEAK_BYPASS_GAIN (0.995F)
/* Deepest allowed single-section cut (dB). As the peaking cut grows,
 * the section's pole magnitude approaches unity and a float DF-I
 * biquad starts amplifying rounding noise (measured runaway within a
 * few blocks). Flooring the cut keeps every section safely damped;
 * total depth still accumulates across neighboring sections. */
#define LIVE_PEAK_CUT_MIN_DB (24.0F) // floor per-section attenuation
/* Fallback commanded-gain exponent for bands with no measurable cascade
 * overlap (inactive / degenerate slots). Active bands use the
 * self-calibrated per-band exponent from LIVE_PEAK_REF_CUT_DB.
 *
 * Background: the exponent de-compounds the SERIAL cascade. A section's
 * realized depth is 2 * peak_exp * command_dB, and a band's region is
 * covered by several peaking sections whose dB cuts add, so a raw
 * exponent of 1 would overshoot the Reduction slider several times
 * over. Calibrating per band keeps the closed-gate response flat and
 * honours the slider. */
#define LIVE_PEAK_GAIN_EXP (0.12F)
/* Reference cut used at design time to measure the cascade overlap. The
 * per-band exponent is -6 dB / overlap(at -6 dB), so a fully closed
 * bank delivers the commanded depth at the reference band regardless
 * of band count or section width. Without this, narrowing the synthesis
 * sections (higher Q) silently halved the depth. */
#define LIVE_PEAK_REF_CUT_DB (6.0F)
/* ---- Automatic pitch comb (inter-harmonic residual cleanup) ----
 * A causal multi-tap comb at the detected pitch period. Its taps sit at
 * whole periods, so harmonics pass at unity while the valleys between
 * them are attenuated (RNNoise/PercepNet pitch filter). Purely from
 * past samples: no added latency. Confidence-gated so noise-only and
 * unvoiced material bypass it exactly. */
#define LIVE_PITCH_MIN_HZ (40.0F)
#define LIVE_PITCH_MAX_HZ (500.0F)
#define LIVE_PITCH_LP_HZ (800.0F)      // pre-decimation low-pass
#define LIVE_PITCH_DECIM_HZ (6000.0F)  // target decimated rate
#define LIVE_PITCH_WINDOW_SEC (0.060F) // pitch analysis window
#define LIVE_PITCH_HOP_SEC (0.010F)    // pitch update interval
#define LIVE_PITCH_CONF_MIN (0.35F)    // below: comb fully bypassed
#define LIVE_PITCH_CONF_FULL (0.60F)   // at/above: comb at full strength
#define LIVE_COMB_PERIODS (5U)         // past periods each side (2*5+1 taps)
#define LIVE_COMB_SMOOTH (0.35F)       // per-hop one-pole for strength and lag
#define LIVE_PITCH_BUF_MAX (1024U)     // decimated analysis ring capacity
/* Direct (1.0) notch Q... analysis slot geometry on synthesis.
 * NOTE: |H(w0)| = A^2 for this RBJ section (the cookbook's A is the
 * amplitude square root), so a section's real depth is 2 * peak_exp *
 * command_dB and LIVE_PEAK_CUT_MIN_DB floors it at 48 dB, not 24. */
#define LIVE_PEAK_Q_MULT (1.0F)
/* Joint gate groups: one Bark group per band at 64 bands (the group
 * layer is a no-op at this resolution; kept for the coarser
 * configurations it was tuned for). Bands tile Bark uniformly, so
 * groups of consecutive bands are equal Bark slices. */
#define LIVE_NUM_GROUPS (64U)
#define LIVE_GROUP_PEAK_TRIG (0.95F)

/* --------------------------------------------------------------------- */
/* 8. Core plumbing: numeric floors and circular-buffer capacity.         */
/* --------------------------------------------------------------------- */

#define SPECTRAL_EPSILON (1e-12F)
#define MAX_SPECTRAL_CIRCULAR_BUFFER_LAYERS 8

/* --------------------------------------------------------------------- */
/* Compile-time assertions for configuration validity                     */
/* --------------------------------------------------------------------- */
_Static_assert(HANN_WINDOW >= 0 && HANN_WINDOW <= 3,
               "HANN_WINDOW must be between 0 and 3");
_Static_assert(HAMMING_WINDOW >= 0 && HAMMING_WINDOW <= 3,
               "HAMMING_WINDOW must be between 0 and 3");
_Static_assert(BLACKMAN_WINDOW >= 0 && BLACKMAN_WINDOW <= 3,
               "BLACKMAN_WINDOW must be between 0 and 3");
_Static_assert(VORBIS_WINDOW >= 0 && VORBIS_WINDOW <= 3,
               "VORBIS_WINDOW must be between 0 and 3");

// Additional C17 compile-time validations
_Static_assert(sizeof(uint32_t) == 4, "uint32_t must be exactly 32 bits");

#endif // SPECBLEACH_CONFIGURATIONS_H
