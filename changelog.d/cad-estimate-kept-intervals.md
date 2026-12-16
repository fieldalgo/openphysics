# Changed

## English

- `simcase.studio`: **the advisory memory of a coupled thermo-elastic run counts the structure results it keeps (CAD document version 14 section 9).** The coupled sum of a `thermo_structural` study with `coupling.thermoelastic` adds (0.34 × max(0, n − 10) + 0.02 × max(0, N − 10)) × T / 1000 MB for n saved intervals and N steps on the structure's T tetrahedra. It adds nothing up to 10 of each, so no estimate decreases, and it refuses nothing. See [the CAD support page](docs/packages/simcase/cad_support.md#runs-and-their-limits).

## 한국어

- `simcase.studio`: **결합 열탄성 실행의 조언용 메모리가 실행이 남기는 구조 결과를 셉니다(CAD 문서 버전 14 9절).** `coupling.thermoelastic`이 있는 `thermo_structural` 연구의 결합 합에 저장 구간 n개와 시간 단계 N개에 대해 구조의 사면체 T로 (0.34 × max(0, n − 10) + 0.02 × max(0, N − 10)) × T / 1000 MB를 더합니다. 각각 10까지는 더하지 않으므로 줄어드는 추정은 없고, 거부하는 것도 없습니다. [CAD 지원 범위](packages/simcase/cad_support.md#실행과-한도)를 보세요.
