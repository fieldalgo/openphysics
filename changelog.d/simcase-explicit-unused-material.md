# Fixed

## English

- simcase `mechanics.explicit_dynamics3d`: a document with contact and a material that no region uses ended with `KeyError: 'youngs_modulus'` after the solve when that material had no Young's modulus. Only the materials of the mesh are read now.

## 한국어

- simcase `mechanics.explicit_dynamics3d`: 접촉이 있는 문서에 어느 영역도 쓰지 않는 재료가 있고 그 재료에 영률이 없으면, 풀이가 끝난 뒤 `KeyError: 'youngs_modulus'`로 멈췄습니다. 이제 메시가 쓰는 재료만 읽습니다.
