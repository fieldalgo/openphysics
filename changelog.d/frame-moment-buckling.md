# Fixed

## English

- `galerkin.frame3d`, `mechanics.frame_buckling3d`: **frame buckling includes lateral-torsional buckling.** The solve used axial forces only, so a frame that its loads bend or twist got a load factor that was too high, or was refused as having nothing to buckle. The geometric terms of bending moments, torsion and shear forces are now included: the L-shaped strip of Code_Aster SSLL105 buckles at 0.679 N (published: 0.680 N; before: 1.648 N) and in the other direction at 1.084 N (1.088 N; before: refused). A hinge and a sliding end turn with their node. **Load factors of bent or twisted frames change**; those of pure compression keep every bit. Studio's frame runs now show the warnings of a run.

## 한국어

- `galerkin.frame3d`, `mechanics.frame_buckling3d`: **골조 좌굴이 횡-비틀림 좌굴을 포함합니다.** 지금까지는 축력만 써서, 하중이 굽히거나 비트는 골조의 하중 계수가 너무 높거나 «좌굴할 것이 없다»고 거부했습니다. 이제 굽힘 모멘트, 비틀림, 전단력의 기하 항을 넣습니다. Code_Aster SSLL105의 L자 띠판은 0.679 N에서 좌굴하고(공개된 값 0.680 N, 전에는 1.648 N), 반대 방향은 1.084 N입니다(1.088 N, 전에는 거부). 힌지와 미끄럼 끝은 절점과 함께 돕니다. **굽거나 비틀리는 골조의 하중 계수가 바뀝니다.** 순수 압축의 값은 비트까지 그대로입니다. Studio의 골조 실행은 이제 실행의 경고를 보여 줍니다.
