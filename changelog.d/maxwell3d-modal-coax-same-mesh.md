# Fixed

## English

- `galerkin` tests: **the stored modal-port coax record accepts the recipe's mesh on Windows.** `test_crosscheck_skfem_maxwell3d_modal.py` compared the mesh it builds (nodes r cos t, r sin t) with the record by the SHA-256 of its float64 coordinates; Windows' cos and sin round some nodes differently in the last bits, so the hash differed and both tests failed there before any value was compared. As in contact2d's stored-value tests, the mesh is now accepted when the hash matches or when its edges are the record's and every node is within 4 machine epsilon of the endpoint coordinates the record stores. The stored values, the thresholds and the record are unchanged.

## 한국어

- `galerkin` 시험: **저장된 modal 포트 coax 기록이 Windows에서도 레시피의 메시를 받아들입니다.** `test_crosscheck_skfem_maxwell3d_modal.py`는 자신이 만든 메시(절점 r cos t, r sin t)를 float64 좌표의 SHA-256으로 기록과 비교했습니다. Windows의 cos와 sin은 일부 절점을 마지막 비트에서 다르게 반올림해 해시가 달라졌고, 값을 비교하기도 전에 두 시험이 실패했습니다. contact2d의 저장값 시험처럼, 이제 해시가 같거나 변이 기록과 같고 모든 절점이 기록에 저장된 끝점 좌표와 기계 엡실론 4배 안에 있으면 메시를 받아들입니다. 저장값, 허용치, 기록은 그대로입니다.
