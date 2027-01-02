# Changed

## English

- `galerkin`, `simcase`: **a compressible run whose gas enters a `SubsonicOutflow` faster than sound is refused instead of returned.** If gas still flows in on the whole over the last tenth of the run and the gas next to that outflow enters at Mach 1 or faster for at least half of that time, the outflow, which gives only its pressure, does not determine the answer: the run raises `CompressibleFlowCollapseError` (`E-SOLVE-STOPPED` in a document) naming that outflow, its fastest entry and the share of time. A Mach 2 duct at 12 times its inflow pressure on 80 × 8 cells had been returned with a largest pressure of 63.9 where 12 is right. A run that entered so only for a while is returned, and its backflow warning names the fastest entry. In Mach 2.2 and 2.5 ducts held above their outflow limits, 18 of 23 answers more than 5 % from the exact shock were refused and none of 30 within 1 %; the refusal stops the end of such runs and not their cause, and the computation can leave the exact answer on a finer mesh while the gas still enters below the sound speed. [Compressible flow](docs/packages/galerkin/compressible_flow.md).

## 한국어

- `galerkin`, `simcase`: **`SubsonicOutflow`로 기체가 음속보다 빠르게 들어오는 압축성 실행을 돌려주지 않고 거절합니다.** 실행의 마지막 10분의 1 동안 기체가 전체로 아직 들어오고 그 유출 옆 기체가 그 시간의 절반 이상 마하 1 이상으로 들어오면, 압력만 주는 유출이 답을 정하지 못합니다. 실행은 그 유출, 가장 빠른 진입, 시간의 몫을 적은 `CompressibleFlowCollapseError`(문서에서는 `E-SOLVE-STOPPED`)를 냅니다. 유입 압력의 12배로 붙든 마하 2 관은 80 × 8칸에서 최대 압력 63.9로 돌려졌습니다(맞는 값 12). 한동안만 그렇게 들어온 실행은 돌려주고, 그 역류 경고가 가장 빠른 진입을 적습니다. 유출 한계 위로 붙든 마하 2.2와 2.5 관에서 정확한 충격파와 5 % 넘게 다른 답 23개 가운데 18개를 거절했고 1 % 안의 답 30개는 하나도 거절하지 않았습니다. 이 거절은 그런 실행의 끝을 막을 뿐 원인을 고치지 않으며, 기체가 아직 음속보다 느리게 들어오는 동안에도 더 고운 격자에서 계산이 정확한 답을 벗어날 수 있습니다. [압축성 유동](packages/galerkin/compressible_flow.md).
