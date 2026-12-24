# Fixed

## English

- CAD meshing: **a narrow free-form band shaped as a cylinder is now laid out like a cylinder.** A fillet stored as a B-spline rather than as a cylinder was sampled as any free-form face, refined only to the size, so a long narrow one was laid in needles (the public NIST FTC-07 e2 face 6691, 232 mm long and 0.4 mm wide: 154 triangles down to 0.56 degrees, which left flat tetrahedra). Where such a face is narrower than an eighth of the size, longer than the size, its kernel triangles have one under 1.5 degrees, and its points lie within a hundredth of the curve tolerance of a cylinder (of a radius at most ten times the band's width), its triangles are laid on that cylinder's lattice and every new point is put on the face's own surface; the face keeps its kind and its deviation is measured from the face as before. Its edges are split at the lattice's step, and a planar band beside it whose fan would be a needle samples its straight side at its width, a straight side stored as a B-spline included. Every other face is sampled as before (a test checks that a band the gates leave keeps its sampling and a true cylinder its lattice).

## 한국어

- CAD 메시: **원통 모양의 좁은 자유 곡면 띠를 이제 원통처럼 나눕니다.** 원통이 아니라 B-스플라인으로 저장된 필렛은 다른 자유 곡면처럼 크기까지만 정련되어, 길고 좁은 것은 바늘로 놓였습니다(공개 NIST FTC-07 e2 면 6691, 길이 232 mm, 폭 0.4 mm: 삼각형 154개, 최소 0.56도, 납작한 사면체를 남김). 그런 면이 크기의 8분의 1보다 좁고, 크기보다 길고, 커널 삼각형에 1.5도 아래가 있고, 점들이 원통(반지름이 띠 폭의 10배 이하)에서 곡선 허용 오차의 100분의 1 안에 있으면, 그 원통의 격자로 삼각형을 놓고 새 점은 모두 면 자신의 곡면 위에 둡니다; 면의 종류는 그대로이고 편차는 전처럼 면에서 잽니다. 그 모서리는 격자의 간격으로 나누고, 그 옆에서 부채꼴이 바늘이 될 평면 띠는 곧은 변을 폭으로 표본합니다(B-스플라인으로 저장된 곧은 변 포함). 다른 면은 모두 전처럼 표본합니다(문턱이 비켜 가는 띠는 표본을, 참 원통은 격자를 그대로 두는지 시험으로 봅니다).
