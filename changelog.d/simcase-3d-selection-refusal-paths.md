# Changed

## English

- `simcase`: **a selection or boundary tag that a 3D component's build cannot resolve is refused at its own path.** Refusals such as *selection 's': no feature 'zz'*, *selection 's' refers to itself* and *selection 's' selects nothing*, raised while the 3D complex is built, carried no `path`; they now carry `geometry.components.<name>.selections.<selection>` (a boundary tag: `geometry.components.<name>.boundary_tags[i].select`). Any other refusal raised without a path inside the build (an internal one) is placed at `geometry.components.<name>` and keeps its class, words and code, also for a component with cylinders or spheres. The words of every refusal are unchanged. Refusals of the document's parser are not part of this: some of them still carry no path. [3D engine](docs/packages/simcase/geometry_engine3d.md#use).

## 한국어

- `simcase`: **3D 구성 요소의 빌드가 풀지 못하는 선택이나 경계 태그는 자기 경로에서 거부됩니다.** 3D 복합체를 만드는 동안 나는 *selection 's': no feature 'zz'*, *selection 's' refers to itself*, *selection 's' selects nothing* 같은 거부에는 `path`가 없었습니다. 이제 `geometry.components.<name>.selections.<selection>`을 가집니다(경계 태그는 `geometry.components.<name>.boundary_tags[i].select`). 빌드 안에서 경로 없이 나는 그 밖의 거부(내부 거부)는 `geometry.components.<name>`에 놓이며 클래스, 문구, 코드는 그대로입니다. 원통이나 구가 있는 구성 요소에서도 같습니다. 모든 거부의 문구는 바뀌지 않습니다. 문서 파서의 거부는 여기에 들지 않으며, 그 일부는 여전히 경로가 없습니다. [3D 엔진](packages/simcase/geometry_engine3d.md#사용).
