#!/usr/bin/env bash

set -euo pipefail

project_root=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source_dir="$project_root/src"
include_dir="$source_dir/include"
build_dir="$project_root/build"
object_dir="$build_dir/obj"
archive="$build_dir/libmathy.a"
compiler_executable="$build_dir/mathyc"
vm_executable="$build_dir/mathy"
ide_executable="$build_dir/mathy-ide"

cc=${CC:-gcc}
read -r -a user_cflags <<< "${CFLAGS:-}"

# Find core library source files (exclude GUI and entry-points)
mapfile -t sources < <(find "$source_dir" -type f -name '*.c' -not -path '*/ide/*' -not -name '*main.c' -print | sort)

if [[ ${#sources[@]} -eq 0 ]]; then
    printf 'No non-entry-point C source files found under %s\n' "$source_dir" >&2
    exit 1
fi

rm -rf "$build_dir"
mkdir -p "$object_dir"

objects=()
for source in "${sources[@]}"; do
    relative_source=${source#"$source_dir/"}
    object="$object_dir/${relative_source%.c}.o"
    mkdir -p "$(dirname "$object")"
    "$cc" "${user_cflags[@]}" -w -std=c11 -Wextra -I"$include_dir" -c "$source" -o "$object" -g
    objects+=("$object")
done

ar rcs "$archive" "${objects[@]}"
printf 'Built %s\n' "$archive"

# Build mathyc (Compiler to binary bytecode)
compiler_source="$source_dir/compiler/compiler_main.c"
if [[ -f "$compiler_source" ]]; then
    compiler_object="$object_dir/compiler/compiler_main.o"
    mkdir -p "$(dirname "$compiler_object")"
    "$cc" "${user_cflags[@]}" -w -std=c11 -Wextra -I"$include_dir" -c "$compiler_source" -o "$compiler_object" -g
    "$cc" "$compiler_object" "$archive" -lm -o "$compiler_executable"
    printf 'Built %s\n' "$compiler_executable"
fi

# Build mathy (VM / Runtime execution engine)
vm_source="$source_dir/vm/vm_main.c"
if [[ -f "$vm_source" ]]; then
    vm_object="$object_dir/vm/vm_main.o"
    mkdir -p "$(dirname "$vm_object")"
    "$cc" "${user_cflags[@]}" -w -std=c11 -Wextra -I"$include_dir" -c "$vm_source" -o "$vm_object" -g
    "$cc" "$vm_object" "$archive" -lm -o "$vm_executable"
    printf 'Built %s\n' "$vm_executable"
fi

# Build mathy-ide (Futuristic Minimalist GUI IDE)
if pkg-config --exists gtk+-3.0; then
    read -r -a gtk_cflags <<< "$(pkg-config --cflags gtk+-3.0)"
    read -r -a gtk_libs <<< "$(pkg-config --libs gtk+-3.0)"

    ide_sources=(
        "$source_dir/ide/ide_symbols.c"
        "$source_dir/ide/ide_highlight.c"
        "$source_dir/ide/ide_session.c"
        "$source_dir/ide/ide_tree.c"
        "$source_dir/ide/ide_main.c"
    )

    ide_objects=()
    for src in "${ide_sources[@]}"; do
        rel=${src#"$source_dir/"}
        obj="$object_dir/${rel%.c}.o"
        mkdir -p "$(dirname "$obj")"
        "$cc" "${user_cflags[@]}" "${gtk_cflags[@]}" -w -std=c11 -Wextra -I"$include_dir" -c "$src" -o "$obj" -g
        ide_objects+=("$obj")
    done

    "$cc" "${ide_objects[@]}" "$archive" "${gtk_libs[@]}" -lm -o "$ide_executable"
    printf 'Built %s\n' "$ide_executable"
else
    printf 'gtk+-3.0 not found, skipping mathy-ide build.\n'
fi

export PATH="$PATH;`pwd`/build"
