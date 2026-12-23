# Fixed

## English

- `galerkin`: a stiffness or conductivity tensor with a zero principal value is refused after its axes are turned too. Rounding made its smallest eigenvalue a few 1e-16, and about half of such tensors passed. The smallest eigenvalue must now be above 1e-12 of the largest entry.
- `simcase` Studio: changing a 3D model with orthotropic materials to a physics that does not read them, such as moisture alone, removes their orthotropic values with a notice. They stayed, the document was refused, and only the file could mend it.

## 한국어

- `galerkin`: 주값 하나가 0인 강성이나 열전도율 텐서를 축을 돌린 뒤에도 거부합니다. 반올림으로 가장 작은 고윳값이 1e-16의 몇 배가 되어 이런 텐서의 절반쯤이 통과했습니다. 이제 가장 작은 고윳값이 가장 큰 성분의 1e-12보다 커야 합니다.
- `simcase` Studio: 직교이방성 재료가 있는 3D 모델을 그 값을 읽지 않는 물리(수분만 등)로 바꾸면 직교이방성 값을 지우고 알립니다. 전에는 값이 남아 문서가 거부되었고 파일에서만 고칠 수 있었습니다.
