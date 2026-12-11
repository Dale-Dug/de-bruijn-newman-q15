# Q15: paper-to-code map

These are unmodified, line-linkable source files from the [Q15 deposit](https://doi.org/10.5281/zenodo.24741562). The numerical receipts, kernel data and proof text remain in the public archive.

| What to review | Where to start |
| --- | --- |
| Release identity and compatibility | [Release verifier](source/verify_release.py#L52), [certificate consumer](source/check_public_certificates.py#L130) |
| Marked double-zero calculation | [Collision driver](source/journal_collision.py#L29), [interval collision](source/evidence/counterfeit_q/verification/certify_q15_collision.py) and [moving disks](source/evidence/counterfeit_q/verification/certify_q15_moving_disks.py) |
| FFT contour bridge and arithmetic | [Validated bridge driver](source/evidence/counterfeit_q/continuation_20261202/validated_fft/certify_fft_bridge.py#L122), [rounding and interpolation check](source/evidence/counterfeit_q/continuation_20261202/validated_fft/check_fft_error_and_interpolation.py), [directed kernel](source/evidence/counterfeit_q/continuation_20261202/validated_fft/theta_kernel.cpp) |
| Tail constants | [Heated AFE constants checker](source/evidence/counterfeit_q/continuation_20261202/tail_analytic/check_heated_afe_constants.py) and the manuscript's analytic appendix |

Run the paper's verification or replay from an unpacked release copy, following its `REPRODUCIBILITY.txt`. This map is an index, not an independent verification.
