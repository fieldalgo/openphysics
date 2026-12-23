# Added

## English

- Studio: the 2D physics page runs `mechanics.contact2d` on all four routes (frictionless or with friction, small or large sliding). Its values are edited by tree row in the reader's units. The page draws:
  - the deformed outline over the undeformed one, at a scale that can be edited;
  - |u| at each step, and the stresses at the last step only;
  - per pair, the contact pressure, gap and tangential traction against the arc length, one curve per chain of the slave surface, with each node's state marked by a shape;
  - the force rows per metre of depth and the force balance from the summary;
  - a load-path slider.

  A run that does not settle names its step. Runs estimated over 30 s ask first, and more than 200,000 nodes × steps are refused before the solve. The shell gains a load-path axis, a deformation, contact profiles and marks, fields given at the last step only and a force balance, each read only from records that carry them.

## 한국어

- Studio: 2D 물리 화면이 `mechanics.contact2d`를 네 경로(마찰 없음 또는 마찰, 작은 또는 큰 미끄러짐) 모두에서 풉니다. 값은 트리 행마다 읽는 쪽의 단위로 고칩니다. 화면은 다음을 그립니다:
  - 변형 전 외곽선 위에, 고칠 수 있는 배율로 변형 외곽선;
  - 걸음마다 |u|, 마지막 걸음에서만 응력;
  - 짝마다 호 길이에 대한 접촉 압력·간격·접선 견인. 종속면의 이어진 부분마다 곡선 하나이고, 절점마다 상태를 모양으로 표시함;
  - 요약에서 가져온, 깊이 1 m당 힘 행과 힘 균형;
  - 하중 경로 슬라이더.

  자리 잡지 않는 실행은 그 걸음을 밝힙니다. 30초 넘게 걸릴 것으로 추정되는 실행은 먼저 묻고, 절점 × 걸음 200,000을 넘으면 풀기 전에 거부합니다. 틀에는 하중 경로 축, 변형, 접촉 분포와 표시, 마지막 걸음에서만 주어지는 장, 힘 균형이 더해지며, 그것을 담은 기록에서만 읽습니다.
