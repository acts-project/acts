#!/usr/bin/env python3
# This file is part of the ACTS project.
#
# Copyright (C) 2016 CERN for the benefit of the ACTS project
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.

"""Render the white-paper catalog as Doxygen pages."""

import argparse
from pathlib import Path
import re
import tomllib


def render_abstract(description: str) -> str:
    description = re.sub(
        r"(?m)^[ \t]*\\(?:begin|end)\{itemize\}[ \t]*$", "", description
    )
    description = re.sub(r"(?m)^[ \t]*\\item[ \t]+", "- ", description)
    return re.sub(r"\$([^$\n]+)\$", r"@f$\1@f$", description).strip()


def render(catalog: Path, output: Path) -> None:
    with catalog.open("rb") as stream:
        papers = tomllib.load(stream)["white_papers"]

    index = ["@page white_papers White papers", "", "- @subpage white_paper_how_to_add"]
    pages = []
    seen = set()
    for paper in papers:
        slug = paper["slug"]
        if not re.fullmatch(r"[a-z0-9]+(?:-[a-z0-9]+)*", slug) or slug in seen:
            raise ValueError(f"Invalid or duplicate white-paper slug: {slug!r}")
        seen.add(slug)
        page_id = "white_paper_" + slug.replace("-", "_")
        index.append(f"- @subpage {page_id}")

        metadata = paper["metadata"]
        links = [f'[Source repository]({paper["repository"]})']
        if pdf_url := paper.get("pdf_url"):
            links.append(f"[PDF]({pdf_url})")
        pages.append(
            "\n".join(
                [
                    f'@page {page_id} {metadata["title"]}',
                    "",
                    " · ".join(links),
                    "",
                    f"@image html white_papers/{slug}.png width=200px",
                    "",
                    "## Authors",
                    "",
                    *(f"- {author}" for author in metadata["authors"]),
                    "",
                    "## Abstract",
                    "",
                    render_abstract(metadata.get("description", "")),
                ]
            )
        )

    output.write_text("\n\n".join(["\n".join(index), *pages]) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    render(args.catalog, args.output)
