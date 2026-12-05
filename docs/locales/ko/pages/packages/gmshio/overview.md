# gmshio — Gmsh와 링크하지 않고 galerkin에 메시 제공

[English](../../../../../packages/gmshio/overview.md) | **한국어**

[영어·한국어 문서와 번역 상태](https://github.com/fieldalgo/openphysics/blob/main/docs/locales/ko/pages/index.md)

`.geo` 스크립트를 작성하고 `gmsh` 명령행 프로그램을 별도 프로세스로 실행한 뒤, 생성된 MSH 4.1 파일을 유한요소 코드에서 바로 사용할 수 있는 numpy 배열로 읽습니다. 노드 좌표, 일관된 방향의 요소, 요소별 영역 ID, 이름별 경계 면을 제공합니다.

Gmsh는 GPL입니다. 이 패키지는 Gmsh Python API를 import하거나 라이브러리에 링크하지 않습니다. 프로그램을 실행하고 출력만 해석하므로 `gmshio`를 사용하는 솔버는 자체 라이선스를 유지합니다. `gmshio` 자체 의존성은 numpy뿐입니다.

## 설치

```bash
# From the repository root
python -m pip install -e packages/gmshio
# plus Gmsh, one of:
pip install gmsh            # PyPI wheel, run with this Python (see below)
# or a system package / download from https://gmsh.info, or set GMSH_EXECUTABLE
```

Gmsh는 `GMSH_EXECUTABLE`(존재하는 경로), PATH의 `gmsh`, 실행 중인 Python에 설치된
`gmsh` PyPI 휠 순서로 찾습니다. 휠에는 Gmsh 프로그램이 없습니다(gmsh 4.15.2, Linux·macOS·Windows).
`gmsh` 모듈, 공유 라이브러리, 그리고 PATH가 주는 `python`을 실행하는 런처 스크립트
`gmsh`(Windows는 `gmsh.bat` 추가)만 있습니다. 그래서 `generate`와 `gmsh_version`은 휠을 실행 중인
인터프리터로 실행합니다:
`[sys.executable, "-P", "-c", "import sys, gmsh; gmsh.initialize(sys.argv, run=True); gmsh.finalize()"]`
(런처의 코드 그대로이며, Python이 격리 모드면 `-I`). 여전히 별도 프로세스입니다.
`gmsh_command()`는 이 명령을, 앞의 두 경우에는 `[경로]`를 돌려줍니다. `find_gmsh()`는 경로를,
휠이면 런처(Windows에서는 CreateProcess가 시작할 수 있는 `gmsh.bat`)나 모듈 파일을 돌려주므로
Gmsh 실행에는 `gmsh_command()`를 쓰십시오. `gmsh_version()`은 `-version`이 실패하면 Gmsh의 출력을
담은 `RuntimeError`를 냅니다.

PATH의 `gmsh`가 휠의 런처일 수 있습니다. 다른 환경의 `bin`/`Scripts`가 PATH에 있거나,
이 환경의 것이 모듈이 없는 `python` 뒤에 있는 경우입니다. 그대로 실행하면 PATH가 주는 `python`이
실행됩니다. gmshio는 런처를 내용으로 알아보고(`import gmsh`와 `gmsh.initialize(sys.argv, run=True)`가
있는 `#!/usr/bin/env python` 스크립트, 또는 옆의 `gmsh`를 실행하는 `gmsh.bat`, LF·CRLF 모두)
그 옆에 설치된 Python으로 실행합니다. `gmsh_command()`는 `[<bin>/python, <bin>/gmsh]`를
돌려줍니다(Windows는 `Scripts\python.exe` 또는 `Scripts` 위의 `python.exe`이며 `gmsh.bat`을 거치지
않음). `pip install --user` 런처처럼 옆에 Python이 없으면 실행 중인 Python에 휠이 있을 때 그것을
실행하고, 없으면 런처를 그대로 실행합니다. PATH의 다른 프로그램과 `GMSH_EXECUTABLE`(런처를
가리켜도)은 그대로 실행하며, `find_gmsh()`는 여전히 PATH가 주는 경로를 돌려줍니다. Linux,
gmsh 4.15.2에서 측정: 모듈이 없는 `python` 뒤의 런처 때문에 `gmsh_version`이
`ModuleNotFoundError: No module named 'gmsh'`로 실패하던 경우가 이제 `4.15.2`를 돌려줍니다. Windows는
CI로만 확인합니다. 이렇게 시작한 Python에도 모듈이 없으면 `generate`와 `gmsh_version`의
`RuntimeError`에 할 일을 덧붙입니다: 휠이 있는 환경을 PATH 앞에 두거나, 실행 중인 Python에 휠을
설치하거나, `GMSH_EXECUTABLE`을 Gmsh 프로그램으로 설정하십시오.

## 사용법

```python
from gmshio import geo, generate, to_fem2d, to_fem3d, read_msh

# 1. a ready-made benchmark geometry -> .geo text -> gmsh -> Mesh -> FEM arrays
mesh = generate(geo.rib_waveguide(slab_thickness=0.3, lc_core=0.1), dim=2)
fem = to_fem2d(mesh)
fem.nodes            # (N, 2)
fem.triangles        # (T, 3) counter-clockwise
fem.regions          # (T,) index into fem.region_names == ["core", "box", "clad"]
fem.boundary_edges   # {"left": (E, 2), "right": ..., "top": ..., "bottom": ...}
fem.region_area("core")   # 7.5 exactly (polygonal regions are reproduced exactly)

# 2. your own planar geometry: list material regions as polygons that tile the domain
g = geo.Geo()
g.add_region("core", [(-1, 0), (1, 0), (1, 0.5), (-1, 0.5)], lc=0.05)
g.add_region("clad", [(-3, -2), (3, -2), (3, 0.5), (1, 0.5), (1, 0), (-1, 0), (-1, 0.5), (-3, 0.5)], lc=0.3)
g.add_region("clad", [(-3, 0.5), (3, 0.5), (3, 2), (-3, 2)], lc=0.3)
fem = to_fem2d(generate(g.render(geo.box_sides(-3, 3, -2, 2)), dim=2))
# shared edges and T-junctions between polygons are resolved automatically

# 3. 3D
fem3 = to_fem3d(generate(geo.box_cavity(1.0, 0.5, 0.75, lc=0.1), dim=3))
fem3.tetrahedra, fem3.boundary_faces["pec"]

# 4. read a .msh you produced yourself (MSH 4.1 ASCII)
mesh = read_msh("model.msh")
mesh.cells("triangle"), mesh.physical_tags("triangle"), mesh.cells_in("pec", "line")
```

새 코드의 표준 판독기는 `gmshio`입니다. MSH 4.1과 Gmsh의 전체 요소 유형을 읽고 Gmsh를 대신
실행합니다. `galerkin.read_msh`는 이미 있는 ASCII 2.2 또는 4.1 파일을 의존성 없이 읽는 엔진의
파서입니다. 평면 메시에 대해 `galerkin.from_mesher(to_fem2d(read_msh(path)))`와 같은 영역,
영역 이름, 이름 붙은 경계 변을 돌려주며, 두 판독기는 Gmsh가 쓴 파일로 서로 대조 검사합니다.

`Mesh.physical_tag(name, dim=None)`과 이를 쓰는 모든 함수(`cells_in`, `to_fem2d`,
`to_fem3d`)는 physical 그룹을 이름 전체로 찾습니다. 한 이름이 여러 차원에서 한 번씩 쓰이면 그
차원들을 밝히는 `KeyError`를 내므로 `dim=`을 주면 됩니다. 같은 차원의 두 그룹 이상이 한 이름을
가지면 어떤 인자로도 구별할 수 없으므로, 그 차원과 태그들을 밝히는 `ValueError`를 냅니다. 이때는
파일에서 한 그룹만 남기고 나머지 이름을 바꾸십시오. 전에는 두 경우 모두 이름이 여러 차원에서
쓰인다고 했습니다.
`physical_tag`와 `cells_in`은 `str`이 아닌 `name`에 `TypeError`를 냅니다. `physical_tag`는
정수(NumPy 정수 포함, 불리언 제외)도 `None`도 아닌 `dim`에도 `TypeError`를 냅니다. 전에는
`physical_tag(1)`이 1이라는 그룹이 없다고 했고, `dim=1.0`이나 `dim=True`는 1차원과 맞았습니다.

`to_fem3d`는 physical surface를 놓인 자리로 나눕니다. 모든 삼각형이 두 사면체에 공유되는 그룹은
메시 안에 있습니다. 두 부피 사이의 인터페이스나 `meshine.write_msh(..., interfaces=True)`의 `"a|b"`
그룹이 그렇고, 이런 그룹은 `FemMesh3D.interior_faces`로 갑니다. 외부 삼각형이 하나라도 있는 그룹을
포함한 나머지는 전처럼 `boundary_faces`와 `boundary_nodes`로 갑니다. 그래서 경계에는 바깥에 닿는
그룹만 남고, `galerkin.from_mesher`가 검사하는 것도 이것입니다. `from_mesher`는 `interior_faces`를
읽지 않습니다. 내부 삼각형은 파일의 순서와 감김 방향을 유지합니다. 내부와 외부 삼각형이 섞인 그룹은
나누지 않으며 `from_mesher`가 외부 면이 아닌 태그 면의 개수를 밝히며 여전히 거부합니다. 나누면
내부 삼각형의 절점이 `boundary_nodes`에서 조용히 빠져, 그룹 전체에 준 값이 일부에만 걸립니다. 이런
그룹은 형상에서 바깥 그룹과 안쪽 그룹 둘로 나누어 정의하십시오. 전에는 모든 surface 그룹이 경계였으므로 그런 파일은
`from_mesher`의 외부 면 검사에서 실패했습니다. 내부 그룹이 없는 메시는 전과 똑같이 변환되고
`interior_faces`는 비어 있습니다. 면 분류 비용은 사면체 384,000개에 약 0.1초입니다.

`to_fem2d`에는 내부 필드가 없습니다. 모든 선분이 두 삼각형에 공유되는, 메시 안의 physical curve(두
면 사이의 인터페이스)는 galerkin 자체 `.msh` 판독기처럼 `boundary_edges`와 `boundary_nodes`에 남고,
`galerkin.from_mesher`도 이를 유지합니다. 그 절점에는 `solve_electrostatics`의 내부 전극이나 지정
온도 같은 값을 줄 수 있습니다. 그 위의 자연 조건(열유속, 대류, 견인력)은 삼각형이 정확히 하나인
변에만 받는 솔버가 거부합니다.

`.geo` 스크립트는 작성자가 선택한 단위를 사용하므로 `gmshio`에는 절대 길이 상수가 없습니다. `Geo`의 점 병합과 T자 접합 분할은 해당 형상의 경계 상자 대각선에 대한 무차원 비율을 사용합니다. `to_fem2d`도 메시 자체의 평면 내 크기로 평면성을 판단하므로, 같은 형상을 마이크로미터 또는 킬로미터로 적어도 같은 위상을 얻습니다.

`Geo(merge_eps=…, param_eps=…)`의 `merge_eps`는 유한하고 0 이상이어야 하고, `param_eps`는
유한하고 [0, 0.5) 안이어야 합니다. 0.5 이상이면 T자 접합을 하나도 나누지 않아, 타일링이 공유 변마다
균열이 있는 메시가 되고 그 균열이 바깥 경계로 태그됩니다. 0은 정확히 같은 값만 맞춘다는 뜻입니다.
`add_region`은 유한한 실수 좌표의 (n ≥ 3, 2) 배열과, `None`이거나 유한한 양수인 `lc`를 받습니다.
`render`는 자기 `lc`가 없는 영역이 `default_lc`를 쓸 때 같은 방식으로 검사합니다. 숫자는 Python·NumPy
정수 또는 실수이며, 문자열은 `TypeError`, 불리언·복소수·NaN·무한대는 인자 이름을 밝힌
`ValueError`입니다. 올바른 입력은 이 검사가 생기기 전과 바이트 단위로 같은 스크립트를 씁니다.

`box_sides(xmin, xmax, ymin, ymax, eps=MERGE_EPS)`는 바깥 변을 중점으로 이름 붙입니다. 중점이 어느 변에서
상자 대각선의 `eps`배 안에 있으면 `left`·`right`·`bottom`·`top`, 그 밖에는 `outer`입니다. 경계값은
유한한 실수이고 `xmin < xmax`, `ymin < ymax`여야 하며, 상자의 폭·높이·대각선도 유한해야 합니다.
`eps`는 유한하고 0 이상이며(0은 정확히 같은 값만 맞춤), `eps`×대각선이 짧은 변의 절반보다 작아야
합니다. 그래야 어떤 점도 마주 보는 두 변의 허용 오차 안에 함께 들지 않습니다. 문자열은 `TypeError`,
불리언·복소수·NaN·무한대·`None`·범위 밖 값은 인자 이름을 밝힌 `ValueError`입니다. 이 검사가 없을 때는
경계를 뒤바꾸면 `left`와 `right`가 뒤바뀌었고, NaN 경계나 음수 `eps`는 모든 변을 `outer`로 만들었습니다.
경계값은 이름 붙일 꼭짓점과 같이 Python float로 비교하므로, NumPy float32 경계도 더 이상 비교를 float32로
반올림하지 않습니다. 그 밖의 올바른 상자는 전과 같은 이름을 붙입니다. `meshine.box_sides`는 같은 검사를
하는 쌍둥이입니다.

`gmshio.geo`의 기본 형상:

| 함수 | 형상 | 영역 / 경계 |
|---|---|---|
| `rib_waveguide(...)` | Hadley (2002) 리브 도파로 단면: 3 µm × 1 µm 리브, 0–0.7 µm 슬랩, 폭 18 µm 영역, 10 µm 기판, 3 µm 클래딩 | `core`, `box`, `clad` / `left right top bottom` |
| `circular_fiber(a, R, lc_core)` | 계단형 굴절률 광섬유: 원형 클래딩 내부 원형 코어, 정확한 원호 | `core`, `clad` / `outer` |
| `box_cavity(a, b, d, lc)` | 직육면체 공진기 | `cavity` / `pec` |

`box_cavity(a, b, d, lc, volume_name="cavity", boundary_name="pec")`는 스크립트 단위로
[0, a] × [0, b] × [0, d] 상자를 만들고 꼭짓점의 메시 크기를 `lc`로 둡니다.
`rib_waveguide`의 리브는 y = 0 위에 놓인 `core_width` × `core_thickness`이고, 영역은 x 방향으로
`domain_width`, y 방향으로 −`substrate_thickness`부터 `cladding_thickness`까지입니다. 즉
`cladding_thickness`는 리브 위 클래딩 두께가 아니라 y = 0에서 위 경계까지의 높이입니다.
`circular_fiber`에서 `lc_clad=None`은 `4 * lc_core`를 뜻합니다.

세 함수의 길이와 메시 크기는 모두 유한하고 0보다 큰 실수(`0 < 값 < inf`)여야 하며,
`slab_thickness`만 0일 수 있습니다. 각 값은 Python `int`·`float` 또는 NumPy 정수·실수
스칼라로 줍니다. `galerkin.solve_cavity_box`와 같은 규칙입니다. 부분끼리도 맞아야 합니다:
`slab_thickness < core_thickness`, `core_width < domain_width`,
`core_thickness < cladding_thickness`, `core_radius < domain_radius`. 호출은 스크립트를 쓰기
전에 오류를 냅니다. `"1"` 같은 문자열은 `TypeError`, 그 밖의 범위 밖 값·NaN·무한대·불리언·
복소수·배열·`None`(`lc_clad` 제외)은 `ValueError`이며, 메시지에 인자 이름과 허용 범위가
나옵니다. 올바른 호출은 이 검사들이 생기기 전과 바이트 단위로 같은 스크립트를 씁니다.

영역 이름과 경계 이름은 큰따옴표 안에 `Physical Surface("core")`처럼 씁니다. 대상은
`Geo.add_region`의 `name`, `Geo.render`의 `boundary_names`(문자열 또는 그 함수가 돌려주는 각
이름), `box_cavity`의 `volume_name`·`boundary_name`, `circular_fiber`의 `core_name`·`clad_name`·
`boundary_name`입니다. 이 이름은 Gmsh와 `.msh`의 `$PhysicalNames` 구역, `read_msh`를 거쳐 그대로
돌아와야 합니다. Gmsh 4.15.2로 측정한 결과, 이름은 큰따옴표(이름이 일찍 끝남), NUL(Gmsh가 거기서
이름을 끝냄), 줄바꿈(`str.splitlines`가 줄을 나누는 모든 문자: `\n`, `\r`, `\x0b`, `\x0c`,
`\x1c`–`\x1e`, `\x85`, U+2028, U+2029. `$PhysicalNames` 줄을 나눔), 짝 없는 서로게이트가 없고
UTF-8로 `MAX_NAME_BYTES` = 128바이트 이하인 `str`이어야 합니다(Gmsh는 앞 128바이트만 남기고 글자를
반으로 자를 수 있음). 빈 이름, 앞뒤 공백, 역슬래시, 탭과 그 밖의 제어문자, 비ASCII 문자는 그대로
돌아왔으므로 받습니다. `generate`는 스크립트를 UTF-8로 쓰고 `read_msh`는 `.msh`를 UTF-8로 읽습니다.
로케일 인코딩(Windows에서는 보통 cp1252 같은 코드 페이지)과 무관합니다. Gmsh 4.15.2는 스크립트에 있는
이름의 바이트를 `.msh`에 그대로 옮기며(Linux의 UTF-8·ASCII·cp1252 로케일에서 측정), meshine의
`write_msh`도 UTF-8로 씁니다. `generate`에 경로로 넘긴 `.geo`는 그대로 Gmsh에 가므로 UTF-8로 저장해야
합니다. UTF-8이 아닌 `.msh`(다른 인코딩으로 저장한 `.geo`에서 나옴)는 경로, 줄, 열과 디코딩되지 않는
바이트를 밝힌 `MshFormatError`입니다. Gmsh의 메시지는 `errors="backslashreplace"`로 UTF-8 디코딩합니다.
Gmsh는 구문 오류 뒤 멈춘 바이트를 인용하는데 그것이 글자의 첫 바이트일 수 있고(`é`이면
`syntax error (\xc3)`), `RuntimeError`는 그런 바이트를 `\xNN`으로 보이며 Gmsh의 메시지를 그대로
전합니다. `str`이 아닌 이름은 `TypeError`, 규칙에 어긋난
이름은 스크립트를 쓰기 전에 `ValueError`입니다. 두 메시지 모두 인자 이름과 받은 값의 `repr`을
알려 주고, `boundary_names` 함수가 돌려준 이름이면 그 변의 중점도 알려 줍니다. `render`는 `str`도
호출 가능한 객체도 아닌 `boundary_names`를 `TypeError`로 거부합니다. `circular_fiber`는 같은
`core_name`과 `clad_name`을 거부합니다. Gmsh 4.15.2는 물리 면이 이미 있다고 알리고도 0으로 끝나며
클래딩에 그룹을 주지 않습니다. 영역과 경계는 같은 이름을 써도 됩니다. Gmsh가 차원으로 구분합니다.
기본 이름과 그 밖의 올바른 이름은 이 검사들이 생기기 전과 바이트 단위로 같은 스크립트를 씁니다.

## 자체 검증

```bash
# From the repository root
python -m pip install pytest -e packages/gmshio
python -m pytest -q tests/gmshio
```

판독기 출력을 자기 자신과 비교하는 대신 솔버가 의존하는 특성을 검사합니다. 다각형 영역의 면적과 상자 부피가 정확히 재현되고, 모든 요소 방향이 양수이며, 태그 경계가 정확히 한 요소에서만 쓰이는 변(면)의 집합과 일치하는지 확인합니다. 광섬유 경계 노드는 실제 원에 1e-9 이내로 놓이고, 원의 다각형 면적 오차는 2차로 감소합니다. 실행 파일이 필요한 시험은 실행 파일이 없으면 skip됩니다.

## 범위와 한계

- MSH 4.1 ASCII만 지원합니다(`gmsh -format msh41`). 바이너리와 이전 버전은 명확한 오류로 거절합니다.
- 텍스트 인코딩: `.geo`와 `.msh`는 어느 로케일에서나 UTF-8입니다. 로케일 사례는 Linux(ASCII·cp1252 로케일, Gmsh 있음·없음)와, Gmsh 없이 Windows 설치 패키지 검사(러너의 코드 페이지)에서 돕니다. Windows에서 Gmsh 자체와 비ASCII 파일 경로는 확인하지 않았습니다.
- `to_fem2d` / `to_fem3d`는 1차 삼각형 / 사면체를 받습니다. 원시 `Mesh`는 Gmsh가 생성한 모든 요소 유형을 보존합니다.
- `Geo`는 직선 변의 다각형을 처리합니다. 곡선은 직접 작성하거나(`circular_fiber` 참조), `Geo.raw` / 자체 `.geo`를 통해 Gmsh OpenCASCADE 커널로 작성합니다.

## 라이선스

Apache License 2.0 — [LICENSE](../../../../../../packages/gmshio/LICENSE), [NOTICE](../../../../../../packages/gmshio/NOTICE)를 참조하세요.

Copyright 2026 Yongha Kim (FieldAlgo)

Gmsh는 GPL-2.0-or-later의 별도 프로그램입니다. 이 패키지에 배포되거나 링크되지 않습니다. `gmshio`는 `.geo` 스크립트를 작성하고 `gmsh` 실행 파일을 자식 프로세스로 실행한 뒤 `.msh` 파일을 읽습니다. 따라서 GPL은 `gmshio` 또는 이를 사용하는 코드로 확장되지 않습니다. Gmsh는 자체 라이선스에 따라 별도로 설치하세요.

이 프로젝트는 Gmsh 프로젝트와 제휴하지 않으며, 그 프로젝트의 보증이나 지원을 받지 않습니다.

