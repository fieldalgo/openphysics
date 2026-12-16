# Changed

## English

- `simcase.studio`: **the estimated time of a coupled thermo-elastic run counts the structure factorization it keeps (CAD document version 14 section 9).** When E has no table and the path is known to be direct before meshing (3N at most 10,000 on the structure's mesh), the structure part is 13 × 10⁻⁶ T + 9.9 × 10⁻¹² F^1.56 + I (1.5 × 10⁻⁹ F + 0.6 × 10⁻⁶ T) s for I structure solves (the iterations times the heat study's steps), in place of version 12's structural term times the iterations. Every other run keeps its earlier time. On several meshes T, N and F are the structure mesh's (version 15 section 8). The time falls on most such runs (a plate at h 2: 7.9 to 5.6 s) and rises slightly only with very many intervals (200 heat steps at h 1.3: 29.1 to 29.3 s). No registered run gains or loses the time warning. See [the CAD support page](docs/packages/simcase/cad_support.md#runs-and-their-limits).

## 한국어

- `simcase.studio`: **결합 열탄성 실행의 예상 시간이 실행이 유지하는 구조 분해를 셉니다(CAD 문서 버전 14 9절).** E에 표가 없고 메시 전에 직접 경로가 확정되면(구조 메시의 3N이 10,000 이하), 구조 부분은 구조 풀이 I번(반복 수 × 열 연구의 시간 단계 수)에 대해 13 × 10⁻⁶ T + 9.9 × 10⁻¹² F^1.56 + I (1.5 × 10⁻⁹ F + 0.6 × 10⁻⁶ T) s이며, 버전 12의 구조항 × 반복 수를 대신합니다. 그 밖의 실행은 시간이 그대로입니다. 메시가 여럿이면 T, N, F는 구조 메시의 값입니다(버전 15 8절). 이런 실행은 대부분 시간이 줄고(h 2 판: 7.9 → 5.6 s), 구간이 아주 많을 때만 조금 늘어납니다(h 1.3에서 열 단계 200개: 29.1 → 29.3 s). 시간 경고가 새로 붙거나 사라지는 등록 실행은 없습니다. [CAD 지원 범위](packages/simcase/cad_support.md#실행과-한도)를 보세요.
