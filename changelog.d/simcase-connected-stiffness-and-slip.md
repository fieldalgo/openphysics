# Added

## English

- `simcase`: **3D documents with bolts, links or springs say when their elements are too stiff.** After the solve, `W-P1-LOCKING` gives how much too small the bolts' adjustment and the motion under the loads come out, judged apart from each other. Until now a thin plate bolted to a block could bend 70 % too little without a word. [How accurate is a bolted joint?](docs/packages/simcase/mechanics_connections3d.md#how-accurate-is-a-bolted-joint).
- `simcase`: **bolted joints report the force along their face** (`shear_force`, `shear_to_normal_ratio`), the moment that twists them (`twisting_moment`) and the friction that holds both (`required_friction_coefficient`). They warn with `W-JOINT-SLIPS` when that is more than friction may give: the joint's new `friction_coefficient`, or 0.2. `I-JOINT-UNCHECKED` says where the slip cannot be judged. Friction itself is not solved. Results are unchanged. [Will the joint slip?](docs/packages/simcase/mechanics_connections3d.md#will-the-joint-slip).

## 한국어

- `simcase`: **볼트, 링크, 스프링이 있는 3D 문서가 요소가 너무 뻣뻣하면 알립니다.** 풀이 뒤에 `W-P1-LOCKING`이 볼트의 조임량과 하중으로 움직인 양이 각각 얼마나 작게 나왔는지 따로 말합니다. 전에는 받침에 볼트로 조인 얇은 판이 말없이 70 % 덜 굽을 수 있었습니다. [볼트 이음은 얼마나 정확한가](packages/simcase/mechanics_connections3d.md#볼트-이음은-얼마나-정확한가).
- `simcase`: **볼트 이음이 면을 따라 미는 힘을 알립니다**(`shear_force`, `shear_to_normal_ratio`). 비트는 모멘트(`twisting_moment`)와 둘을 버티는 데 필요한 마찰계수(`required_friction_coefficient`)도 줍니다. 그 계수가 한계를 넘으면 `W-JOINT-SLIPS`를 냅니다. 한계는 이음의 새 키 `friction_coefficient`이고, 없으면 0.2입니다. 미끄럼을 판정하지 못하는 이음은 `I-JOINT-UNCHECKED`가 알립니다. 마찰 자체는 풀지 않습니다. 결과 값은 그대로입니다. [이음이 미끄러질까](packages/simcase/mechanics_connections3d.md#이음이-미끄러질까).
