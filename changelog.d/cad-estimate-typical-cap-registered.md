# Changed

## English

- `simcase.studio`: **the registered-run test expects CR4's capped typical time.** In `test_studio_cad_estimate_registered.py`, CR4's refused thermo-structural step (iterations 1) now has a typical time of 2.4 s instead of 3.0 s, equal to its unchanged worst. The user approved this change on 2026-12-16. Every other row is unchanged. See [the CAD support page](docs/packages/simcase/cad_support.md#runs-and-their-limits).

## 한국어

- `simcase.studio`: **등록 실행 시험이 CR4의 상한이 적용된 보통 시간을 기대합니다.** `test_studio_cad_estimate_registered.py`에서 CR4의 거부된 열구조 단계(iterations 1)의 보통 시간은 이제 3.0 s가 아니라 2.4 s이며, 바뀌지 않은 최악 시간과 같습니다. 사용자가 2026-12-16에 이 변경을 승인했습니다. 다른 행은 모두 그대로입니다. [CAD 지원 범위](packages/simcase/cad_support.md#실행과-한도)를 보세요.
