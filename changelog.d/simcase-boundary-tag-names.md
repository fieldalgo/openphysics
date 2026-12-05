# Fixed

## English

- `simcase`: **a `boundary_tags` tag follows the .msh name rule of meshine `write_msh` and gmshio.** A tag is written as a physical name of a .msh file, but the reader refused only a quote and `\n`. A tag holding NUL, `\r` or another `str.splitlines` break, or more than 128 UTF-8 bytes, was read and meshed, then lost or changed in the written .msh (galerkin `write_msh`, Gmsh 4.15.2 and `gmshio.read_msh` measured on the 2D region and 3D meshloom routes). The reader now refuses an empty tag, a double quote, NUL, any line break, a lone surrogate and more than 128 bytes in UTF-8 with `E-VALUE-FORM` at `geometry.components.<name>.boundary_tags[<i>].tag`, naming the character and its index (or the byte count) and the tag's `repr`; a tag that is not a string is refused the same way. Every stored example and fixture tag reads as before, and parsed geometry and run results are unchanged. Feature, region and material names keep their rule. [Mesh tags](docs/packages/simcase/geometry_document.md#mesh-tags-frozen).

## 한국어

- `simcase`: **`boundary_tags`의 태그가 meshine `write_msh`·gmshio의 .msh 이름 규칙을 따릅니다.** 태그는 .msh 파일의 물리 이름으로 쓰이는데, 읽는 단계는 따옴표와 `\n`만 거부했습니다. NUL, `\r`이나 다른 `str.splitlines` 줄바꿈이 들었거나 UTF-8로 128바이트를 넘는 태그는 읽히고 메시까지 만들어진 뒤, 쓴 .msh에서 사라지거나 바뀌었습니다(2D 영역 경로와 3D meshloom 경로에서 galerkin `write_msh`, Gmsh 4.15.2, `gmshio.read_msh`로 측정). 이제 빈 태그, 큰따옴표, NUL, 모든 줄바꿈, 짝 없는 서로게이트, UTF-8 128바이트 초과를 `geometry.components.<name>.boundary_tags[<i>].tag` 경로의 `E-VALUE-FORM`으로 거부하고, 메시지에 문자와 그 위치(또는 바이트 수)와 태그의 `repr`을 밝힙니다. 문자열이 아닌 태그도 같은 방식으로 거부합니다. 저장된 예제와 고정 파일의 태그는 모두 전과 같이 읽히고, 읽은 기하와 실행 결과는 바뀌지 않습니다. 특징·영역·재료 이름 규칙은 그대로입니다. [메시 태그](packages/simcase/geometry_document.md#메시-태그동결).
