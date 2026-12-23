# Added

## English

- `galerkin`: **3D ray tracing through regions of given refractive index.** `galerkin.ray_tracing.trace_rays_3d` follows rays of geometrical optics through a tetrahedral mesh: straight in regions of constant index, curved where it varies (vertex values or a callable), with refraction and total reflection between regions and mirrors at tagged walls. It returns paths, directions and optical path lengths, not intensities, and leaves out diffraction. For curved surfaces, `surface_normals` takes smooth or exact normals, which make a lens focus second order in the mesh size instead of first. Checked against closed forms, exact lens traces and Optiland (1.8e-4 of the focal length on the finest mesh, gate 1e-3). **Registered, not met:** n sin θ through a layered index was to hold to 1e-11 and holds to the second order of the step (rms 3.0e-6 to 5.0e-5 at steps of 0.01 to 0.04 m). physmat's registry gains `ray_direction`, `step_length`, `path_length` and `optical_path_length`. [Ray tracing](docs/packages/galerkin/ray_tracing.md).

## 한국어

- `galerkin`: **굴절률이 주어진 영역 속 3D 광선 추적.** `galerkin.ray_tracing.trace_rays_3d`가 기하광학의 광선을 사면체 메시 속에서 따라갑니다. 굴절률이 일정한 영역은 직선, 변하는 영역(꼭짓점 값 또는 함수)은 곡선으로 가고, 영역 사이에서는 굴절·전반사하며 태그한 벽은 거울이 될 수 있습니다. 경로, 방향, 광로 길이를 돌려주고 세기와 회절은 없습니다. 굽은 면에는 `surface_normals`로 매끈한 법선이나 정확한 법선을 줄 수 있고, 그러면 렌즈 초점 오차가 메시 크기에 대해 1차가 아니라 2차로 줄어듭니다. 닫힌 꼴, 정확한 렌즈 추적, Optiland와 비교했습니다(가장 고운 메시에서 초점 거리의 1.8e-4, 기준 1e-3). **등록, 미충족:** 층상 굴절률에서 n sin θ가 1e-11로 보존되는 것이 기준이었으나 단계의 2차 오차까지만 맞습니다(단계 0.01~0.04 m에서 제곱평균 3.0e-6~5.0e-5). physmat 등록부에 `ray_direction`, `step_length`, `path_length`, `optical_path_length`가 생겼습니다. [광선 추적](packages/galerkin/ray_tracing.md).
