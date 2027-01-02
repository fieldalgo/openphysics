# Fixed

## English

- A box in Studio's 3D builder that shared its region name with a layer (a box *SiO2* beside a layer of SiO2, both read by `heat_source_density.SiO2`) lost its heat source without a word when it was renamed: the key stayed on the layer alone (0.540 W became 0.396 W on card 1 with such a box). The per-region values of that name (`heat_source_density`, `material_axes`, the initial fields, `narrow_ducts`, `porous_regions`) are now given to the new name too, with the same value, and the notice says so; a region string cannot name both and is named in the notice. A layer whose region is its material, moved to another material while another region keeps the old name, is split the same way when the new name is a region of its own (0.144 W before, 0.540 W now), and otherwise the notice says the values no longer reach the layer. A feature is also no longer renamed *void*, *domain*, a face tag of the domain or, unless it is a layers feature, a selection's or a boundary tag's name, which the engine refused after the rename. [Studio workspace](docs/packages/simcase/workspace.md).

## 한국어

- Studio 3D 빌더에서 층과 영역 이름을 나눠 쓰는 상자(SiO2 층 옆의 상자 *SiO2*; `heat_source_density.SiO2`가 둘 다 읽음)의 이름을 바꾸면 키가 층에만 남아 상자의 발열이 말없이 빠졌습니다(그런 상자를 둔 카드 1에서 0.540 W가 0.396 W로). 이제 그 이름의 영역별 값(`heat_source_density`, `material_axes`, 초기 장, `narrow_ducts`, `porous_regions`)을 새 이름에도 같은 값으로 주고 알림이 그렇다고 말합니다. 영역 문자열은 둘을 함께 가리킬 수 없어 알림에 적습니다. 영역이 재료에서 오는 층의 재료를 바꾸었는데 다른 영역이 옛 이름을 지키면, 새 이름이 따로 있는 영역일 때 같은 방식으로 나누고(전 0.144 W, 이제 0.540 W), 그렇지 않으면 값이 층에 닿지 않는다고 알립니다. 특징 이름을 *void*, *domain*, 영역의 면 태그, 그리고 layers 특징이 아니면 선택이나 경계 태그의 이름으로 바꾸는 것도 이제 바로 거부합니다(전에는 바꾼 뒤 엔진이 거부). [Studio 작업 공간](packages/simcase/workspace.md).
