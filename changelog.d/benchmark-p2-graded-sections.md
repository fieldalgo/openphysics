# Added

## English

- Benchmarks: **pre-registered study of P2 with corner-graded meshes on 25 reference line sections.** It asks whether P2 passes the accuracy and cost criteria that SIPI's default line mesh (P1, grade 0.15) failed for every grade candidate in an independent study. No setting passes. P2 with corner grading at `h = f/4` meets accuracy everywhere (worst 0.026 %, against the default's up to 0.53 %) with half the nodes. It fails cost: unknowns median 1.96, time median 1.76, against 1.6 and 1.5. The P2 solve, about 10 times sipi's P1 solve per unknown, sets the time. A faster mesher raises the time ratio, because the default is mesh-bound. [Results](benchmarks/p2_graded_sections.md).

## 한국어

- 벤치마크: **25개 기준 선로 단면에서 모서리 등급 메시 P2의 사전 등록 연구.** 독립 연구에서 SIPI 기본 선로 메시(P1, grade 0.15)의 모든 grade 후보가 통과하지 못한 정확도·비용 기준을 P2가 통과하는지 묻습니다. 통과한 설정은 없습니다. `h = f/4` 모서리 등급 P2는 절점 절반으로 모든 단면에서 정확도를 만족합니다(최악 0.026 %, 기본은 최대 0.53 %). 그러나 비용 기준에서 탈락합니다. 미지수 중앙 1.96, 시간 중앙 1.76이고 한도는 1.6과 1.5입니다. 시간은 미지수당 sipi P1 풀이의 약 10배인 P2 풀이가 정합니다. 기본이 메시 생성에 묶여 있어서 메시 생성이 빨라지면 시간 비가 오히려 커집니다. [결과](../../../../benchmarks/p2_graded_sections.md).
