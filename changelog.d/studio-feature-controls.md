# Fixed

## English

- Studio's 3D builder deletes, with a feature, the `mesh.controls` entries that select it (by its name or `{"feature": id}`; an entry that selects it with others, `{"any": [...]}`, stays for the others), and every other entry when only a layers feature is left, which takes none; the notice counts them, and one Undo brings all back. A renamed feature's entries follow its name. Before, deleting a feature that a mesh control selected left a document the engine refused, with no way out in Studio but Undo.

## 한국어

- Studio의 3D 빌더는 특징을 지울 때 그 특징을 고르는 `mesh.controls` 항목(이름이나 `{"feature": id}`; 다른 것과 함께 고르는 `{"any": [...]}` 항목은 나머지를 위해 남음)을 함께 지우고, layers 특징 하나만 남으면 그 경로가 받지 않는 나머지 항목도 지웁니다. 알림이 그 수를 말하고, 실행 취소 한 번이면 모두 돌아옵니다. 이름을 바꾼 특징의 항목은 새 이름을 따릅니다. 전에는 메시 제어가 고르는 특징을 지우면 엔진이 거부하는 문서가 남았고, Studio에서는 실행 취소 말고 나갈 길이 없었습니다.
