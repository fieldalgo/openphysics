# Added

## English

- `simcase`: **The 3D electromagnetic and acoustic results can be opened in ParaView.** `simcase.export` refused ten kinds as an unsupported layout: `em.electrostatics3d`, `em.electroquasistatic3d`, `em.transient_electroquasistatic3d`, `em.magnetostatics3d`, `em.eddy_current3d`, `em.transient_eddy3d`, `em.moving_conductor3d`, `em.induction_heating3d`, `acoustics.pressure3d` and `acoustics.modes3d`. `export_fields` and `export_xdmf` now write every saved field of them with its unit and the region of each tetrahedron, and `export_time_series` every stored time of the two transient kinds. The file says which frequency a complex field belongs to and that its parts are peak values. The paths of `em.charged_particles3d`, `flow.particles3d` and `em.rays3d` are still refused, and the message says why. Saved results are unchanged. [Viewing in ParaView](docs/packages/simcase/overview.md#viewing-in-paraview).

## 한국어

- `simcase`: **3D 전자기·음향 결과를 ParaView에서 열 수 있습니다.** `simcase.export`가 지원하지 않는 배치라며 거절하던 열 종류는 `em.electrostatics3d`, `em.electroquasistatic3d`, `em.transient_electroquasistatic3d`, `em.magnetostatics3d`, `em.eddy_current3d`, `em.transient_eddy3d`, `em.moving_conductor3d`, `em.induction_heating3d`, `acoustics.pressure3d`, `acoustics.modes3d`입니다. 이제 `export_fields`와 `export_xdmf`가 저장된 장을 모두 단위와 사면체의 영역과 함께 쓰고, `export_time_series`는 과도 두 종류의 저장된 모든 시각을 씁니다. 파일은 복소수 장의 주파수와, 두 부분이 봉우리 값이라는 것을 말합니다. `em.charged_particles3d`, `flow.particles3d`, `em.rays3d`의 경로는 여전히 거절하며 메시지가 그 까닭을 말합니다. 저장되는 결과는 바뀌지 않습니다. [ParaView로 보기](packages/simcase/overview.md#paraview로-보기).
