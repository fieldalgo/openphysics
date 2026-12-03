# Fixed

## English

- `gmshio`: **`geo.rib_waveguide` and `geo.circular_fiber` refuse dimensions they cannot mesh when they are called.** A negative `core_width` gave the same mesh as a positive one, a negative `substrate_thickness` put the substrate above y = 0 on top of the core, a negative or NaN mesh size still meshed, and a domain narrower than the rib, a top boundary at or below the rib or an infinite `domain_radius` failed only later in Gmsh or `to_fem2d` with unrelated messages. Every length and mesh size must now be a finite positive Python or NumPy integer or float (`slab_thickness` may be zero), and the parts must fit (`slab_thickness < core_thickness`, `core_width < domain_width`, `core_thickness < cladding_thickness`, `core_radius < domain_radius`). Text raises `TypeError` and everything else out of range `ValueError`, both naming the argument, the rule `box_cavity` already follows. A valid call writes the same bytes as before. [gmshio](docs/packages/gmshio/overview.md).

## 한국어

- `gmshio`: **`geo.rib_waveguide`와 `geo.circular_fiber`가 메시를 만들 수 없는 치수를 호출 시점에 거부합니다.** 음수 `core_width`는 양수와 같은 메시를 만들었고, 음수 `substrate_thickness`는 기판을 y = 0 위 코어 자리에 겹쳐 놓았으며, 음수나 NaN 메시 크기도 그대로 메시되었습니다. 리브보다 좁은 영역, 리브 높이 이하의 위 경계, 무한대 `domain_radius`는 나중에 Gmsh나 `to_fem2d`에서 무관한 메시지로만 실패했습니다. 이제 모든 길이와 메시 크기는 유한한 양의 Python·NumPy 정수 또는 실수여야 하고(`slab_thickness`는 0 가능), 부분끼리 맞아야 합니다(`slab_thickness < core_thickness`, `core_width < domain_width`, `core_thickness < cladding_thickness`, `core_radius < domain_radius`). 문자열은 `TypeError`, 그 밖의 범위 밖 값은 `ValueError`이며 둘 다 인자 이름을 알려 줍니다. `box_cavity`가 이미 따르는 규칙입니다. 올바른 호출은 이전과 같은 바이트를 씁니다. [gmshio](packages/gmshio/overview.md).
