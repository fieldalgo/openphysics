# Fixed

## English

- `simcase`: **a 3D document no longer fails because of tetrahedra without volume.** The mesher can leave a few whose four nodes lie in one plane, mostly between equal cylinders. The solve then ended with "does not balance" or "needs nondegenerate tetrahedra", or ran with them. They are now removed as in Studio's CAD meshes; meshes without them are unchanged. Of 200 random components 9 were affected.

## 한국어

- `simcase`: **부피가 없는 사면체 때문에 3D 문서가 실패하지 않습니다.** 메셔는 네 꼭짓점이 한 평면에 있는 사면체를 몇 개 남길 수 있고, 주로 크기가 같은 원기둥 사이에서 생깁니다. 그러면 풀이가 "does not balance"나 "needs nondegenerate tetrahedra"로 끝나거나 그대로 돌았습니다. 이제 Studio의 CAD 메시와 같은 방법으로 없앱니다. 그런 사면체가 없는 메시는 그대로입니다. 무작위 구성 200개 가운데 9개가 해당했습니다.
