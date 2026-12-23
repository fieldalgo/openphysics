# Fixed

## English

- `galerkin.frame3d`, `mechanics.frame_buckling3d`: **frame buckling no longer keeps quiet about lateral-torsional buckling.** The solve uses axial forces only. A frame that its loads bend or twist can buckle sideways with twist at a much lower load: a published L-shaped strip buckles at 0.680 N where the solve gives 1.648 N. The solve now gives a `FrameMomentWarning`, documents and Studio show `W-BENDING-BUCKLING`, and the refusals of frames that the axial forces do not buckle say that the loads need not be safe. Load factors are not changed.

## 한국어

- `galerkin.frame3d`, `mechanics.frame_buckling3d`: **골조 좌굴이 횡-비틀림 좌굴을 빼면서 아무 말도 하지 않던 것을 고쳤습니다.** 이 풀이는 축력만 씁니다. 하중이 굽히거나 비트는 골조는 훨씬 낮은 하중에서 옆으로 휘며 비틀려 좌굴할 수 있습니다. 공개된 L자 띠판은 0.680 N에서 좌굴하는데 이 풀이는 1.648 N을 줍니다. 이제 풀이가 `FrameMomentWarning`을 내고, 문서와 Studio는 `W-BENDING-BUCKLING`을 보여 줍니다. 축력이 좌굴시키지 않는 골조의 거부 문장도 하중이 안전하다는 뜻이 아니라고 적습니다. 하중 계수는 바꾸지 않습니다.
