# Changed

## English

- Studio CAD: **a second run on the same mesh no longer repeats the checks before meshing.** The server keeps that no two bodies nearly touch and how many tetrahedra it expects, under everything the two checks read: the meshing input, sizes, exact measures, contacts and the checks' own numbers. Refusals are worked out anew and the limits are compared in every run. On a package with 400 bumps a second heat run takes 4.8 s instead of 9.0 s when its meshing input is kept too. Replies and records are the same. [Stage 7d2 section 6](docs/packages/simcase/cad_stage7d2.md).

## 한국어

- Studio CAD: **같은 메시의 두 번째 실행은 메시 전의 검사를 되풀이하지 않습니다.** 서버가 거의 닿는 두 물체가 없다는 것과 예상 사면체 수를 간직합니다. 두 검사가 읽는 모든 것, 곧 메시 입력, 크기, 정확한 측정값, 접촉, 검사 자신의 상수로 찾습니다. 거부는 매번 새로 구하고 한계는 모든 실행에서 비교합니다. 범프 400개의 패키지에서 메시 입력도 간직되어 있으면 두 번째 열 해석이 9.0초 대신 4.8초 걸립니다. 응답과 기록은 같습니다. [7d2단계 6절](packages/simcase/cad_stage7d2.md).
