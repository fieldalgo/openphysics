# Fixed

## English

- CAD meshing: **a face of a spindle torus (major radius below the tube's) now meshes on the torus lattice** when it lies on the outer sheet away from the axis; it was refused `surface`. The lattice's conformal meridian coordinate took only ring tori; on a spindle torus it is 2r/√(r²−R²)·atanh(√((r−R)/(r+R))·tan(ψ/2)), defined where the distance from the axis R + r cos ψ is positive. A face that reaches that limit, and a horn torus, are still not laid. Such a face comes from a short fillet beside another blend (the public NIST FTC-07 face 1889: R 1.4819 mm, r 3.0518 mm). Revolved parts with R 1.5 mm and r 3 mm (full and 90-degree turns, arcs up to 118 degrees) mesh to within 2e-2 of Pappus's volume at h 1 mm, the error falling 3 to 4 times as h halves.

## 한국어

- CAD 메시: **스핀들 토러스(주반지름이 관 반지름보다 작음)의 면을 이제 토러스 격자로 메시합니다.** 축에서 떨어진 바깥 겹에 있는 면이 대상이고, 전에는 `surface`로 거부했습니다. 격자의 등각 자오선 좌표는 고리 토러스만 받았습니다. 스핀들 토러스에서는 2r/√(r²−R²)·atanh(√((r−R)/(r+R))·tan(ψ/2))이며, 축으로부터의 거리 R + r cos ψ가 양수인 곳에서 정의됩니다. 그 한계에 닿는 면과 호른 토러스는 여전히 격자에 놓지 않습니다. 이런 면은 다른 블렌드 옆의 짧은 필렛에서 나옵니다(공개 NIST FTC-07 면 1889: R 1.4819 mm, r 3.0518 mm). R 1.5 mm, r 3 mm의 회전 부품(한 바퀴와 90도, 118도까지의 호)은 h 1 mm에서 파푸스 부피의 2e-2 안으로 메시되며 h를 반으로 줄이면 오차가 3~4배 줄어듭니다.
