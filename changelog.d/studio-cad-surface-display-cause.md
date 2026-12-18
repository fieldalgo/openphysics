# Changed

## English

- Studio: **a face the CAD kernel cannot draw is refused for meshing without advice that cannot help.** For `CAD_MESH_UNSUPPORTED` with reason `surface` and `cause` `display` (the kernel's display mesh gives the face no triangle, as for a horn torus), Studio no longer suggests a larger size or curve tolerance. It names the face, says the surface shape is not supported, and suggests changing the shape, for example moving the profile off the axis. Without a cause, the words are unchanged.

## 한국어

- Studio: **CAD 커널이 그리지 못하는 면을 메시에서 거부할 때 도움이 되지 않는 조언을 하지 않습니다.** `CAD_MESH_UNSUPPORTED`의 reason이 `surface`이고 `cause`가 `display`이면(커널의 표시 메시가 그 면에 삼각형을 하나도 주지 않음, 혼 토러스처럼), Studio는 크기나 곡선 허용오차를 키우라고 하지 않습니다. 대신 면 이름과 함께 이 곡면 모양은 지원하지 않는다고 알리고, 예를 들어 프로파일을 축에서 떼어 놓는 식으로 모양을 바꾸라고 권합니다. cause가 없으면 문구는 그대로입니다.
