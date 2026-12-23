# Fixed

## English

- `simcase`: **a `mesh.grading` that no physics of the document reads gives the warning `W-MESH-GRADING-UNUSED`.** Only `em.modes2d` grades its mesh with it; the other 2D types took it and meshed without it, saying nothing. `--strict` refuses the document. The unread grading is also left out of the mesh estimate, which could refuse a document for elements that were never built. To refine, use `mesh.controls` or a smaller `element_size`. [Document format](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **문서의 어떤 물리도 읽지 않는 `mesh.grading`에 경고 `W-MESH-GRADING-UNUSED`를 냅니다.** 이 키로 메시를 조절하는 것은 `em.modes2d`뿐이고, 다른 2D 종류는 키를 받고도 아무 말 없이 쓰지 않았습니다. `--strict`는 그 문서를 거부합니다. 읽지 않는 grading은 메시 추정에서도 빠집니다. 전에는 만들지도 않을 요소 때문에 문서를 거부할 수 있었습니다. 촘촘히 하려면 `mesh.controls`나 더 작은 `element_size`를 쓰십시오. [문서 형식](packages/simcase/document_format.md).
