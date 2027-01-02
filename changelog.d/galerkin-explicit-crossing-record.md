# Fixed

## English

- `galerkin`: **the explicit-dynamics page no longer says crossing plates sink in silence.** It said two plates meeting node on face (XW1 at offset 0) went 1.4 to 1.8 mm into each other without a warning. That was a wrong measure: the lowest node of the upper plate anywhere, which lies beside the lower plate where the upper bends down. Measured as the true overlap (any node or point along an edge of one plate inside the other), the contact holds them at 0 to 0.14 mm, and with contact off the same plates overlap by 2.0 mm. XW1 is met. The D8 row no longer says ContactResolutionWarning was removed: the run-time patch warning fires there, rightly. [Explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md#use-and-refusals).

## 한국어

- `galerkin`: **양해법 동역학 페이지가 더는 교차하는 판이 조용히 가라앉는다고 하지 않습니다.** 절점과 면으로 만나는 두 판(오프셋 0의 XW1)이 경고 없이 서로 1.4–1.8 mm 들어간다고 했으나, 그것은 잘못된 척도였습니다: 어디서든 위 판의 가장 낮은 절점으로, 위 판이 굽어 내려가는 아래 판 옆에 있습니다. 참 겹침(한 판의 절점이나 모서리 위 점이 다른 판 안에 든 깊이)으로 재면 접촉이 0–0.14 mm로 붙잡으며, 접촉을 끄면 같은 판이 2.0 mm 겹칩니다. XW1은 충족입니다. D8 행도 더는 ContactResolutionWarning을 없앴다고 하지 않습니다: 그곳에서 실행 중 패치 경고가 맞게 나옵니다. [양해법 동역학](packages/galerkin/explicit_dynamics3d.md#사용과-거부).
