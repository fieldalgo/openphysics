# Added

## English

- `simcase`: **natural frequencies and linear buckling of plates, laminates and shells from a JSON document**: `mechanics.plate_modes2d`, `mechanics.plate_buckling2d`, `mechanics.shell_modes3d` and `mechanics.shell_buckling3d`.
  - The section, plies, surface, supports and loads are written as for `mechanics.plate2d` and `mechanics.shell3d`. The summary gives the frequencies, or the critical load factor.
  - The buckling summary says when the same loads reversed buckle the structure no later (`reversed_load_factor`). In the shipped carbon plate in shear that is at a third of the load.
  - It also says that this is the buckling of the perfect shape: nothing after the first buckling is solved, and imperfections can lower the real load a great deal.
  - Every array equals the engine called directly, bit for bit, on all eight paths. Simply supported plates are within 2.4e-4 (frequency) and 2.3e-3 (buckling) of Navier solutions on 32 × 32 cells.

  [Frequencies and buckling of plates and shells](docs/packages/simcase/mechanics_shell_modes.md).

## 한국어

- `simcase`: **판, 적층판, 쉘의 고유진동수와 선형 좌굴을 JSON 문서로 풉니다**: `mechanics.plate_modes2d`, `mechanics.plate_buckling2d`, `mechanics.shell_modes3d`, `mechanics.shell_buckling3d`.
  - 단면, 층, 곡면, 지지, 하중은 `mechanics.plate2d`, `mechanics.shell3d`와 똑같이 적습니다. 요약에서 진동수나 임계 하중계수를 읽습니다.
  - 같은 하중을 뒤집었을 때 더 늦지 않게 좌굴하면 좌굴 요약이 알려 줍니다(`reversed_load_factor`). 함께 넣은 전단 탄소 섬유 판 예제는 뒤집으면 3분의 1 하중에서 좌굴합니다.
  - 완전한 형상의 좌굴이라는 점도 적습니다. 첫 좌굴 이후는 풀지 않으며, 초기 결함이 실제 하중을 크게 낮출 수 있습니다.
  - 여덟 경로 모두 모든 배열이 엔진을 직접 부른 결과와 비트까지 같습니다. 단순 지지 판은 32 × 32칸에서 Navier 해와 진동수 2.4e-4, 좌굴 2.3e-3 안에서 같습니다.

  [판과 쉘의 고유진동수와 좌굴](packages/simcase/mechanics_shell_modes.md).
