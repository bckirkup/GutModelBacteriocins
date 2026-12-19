"""Fail-closed ECR archival-tag launch guard for GutIBM campaigns.

Campaign job definitions must reference a canonical digest-only ECR image URI
whose live ECR metadata still carries at least one permanent lifecycle-exempt
archival tag (``campaign-*`` or ``release-*``).  This prevents launching or
resuming campaigns on untagged or mutable-tag-only digests that ECR lifecycle
rules can expire mid-campaign.
"""
from __future__ import annotations

import re
from typing import Any

CANONICAL_ECR_IMAGE_RE = re.compile(
    r"^(?P<account>[0-9]{12})\.dkr\.ecr\.(?P<region>[a-z0-9-]+)\.amazonaws\.com/"
    r"(?P<repository>[a-z0-9._/-]+)@(?P<digest>sha256:[0-9a-f]{64})$"
)

ARCHIVAL_TAG_RE = re.compile(
    r"^(?:campaign-[a-z0-9][a-z0-9._-]{1,48}-[0-9a-f]{8}-[0-9]{8}"
    r"|release-v[0-9]+\.[0-9]+\.[0-9]+-[0-9a-f]{8})$"
)


def parse_canonical_ecr_image(image: str) -> tuple[str, str]:
    """Validate canonical digest-only ECR image URI and return (repository, digest)."""
    if not isinstance(image, str):
        raise TypeError(f"ECR image reference must be a string, got {type(image).__name__}")
    match = CANONICAL_ECR_IMAGE_RE.fullmatch(image)
    if match is None:
        raise ValueError(
            f"ECR image reference must be a canonical digest-only URI "
            f"(<account>.dkr.ecr.<region>.amazonaws.com/<repo>@sha256:<64-hex>): {image!r}"
        )
    return match.group("repository"), match.group("digest")


def _describe_ecr_image(ecr: Any, repository: str, digest: str, image: str) -> dict[str, Any]:
    try:
        from botocore.exceptions import BotoCoreError, ClientError

        aws_errors: tuple[type[BaseException], ...] = (BotoCoreError, ClientError)
    except ModuleNotFoundError:
        aws_errors = ()
    try:
        return ecr.describe_images(
            repositoryName=repository,
            imageIds=[{"imageDigest": digest}],
        )
    except aws_errors as exc:
        raise ValueError(f"ECR describe_images failed for {image}: {exc}") from exc


def verify_archival_ecr_image(ecr: Any, image: str) -> dict[str, Any]:
    """Fail-closed validation that ``image`` is a live ECR digest with an archival tag."""
    repository, digest = parse_canonical_ecr_image(image)
    response = _describe_ecr_image(ecr, repository, digest, image)
    details = response.get("imageDetails", [])
    if len(details) != 1:
        raise ValueError(
            f"ECR did not return exactly one image detail for {image} (got {len(details)})"
        )
    raw_tags = details[0].get("imageTags") or []
    tags = [str(tag) for tag in raw_tags]
    if not tags:
        raise ValueError(
            f"ECR image {image} is untagged and eligible for lifecycle expiry"
        )
    archival_tags = [tag for tag in tags if ARCHIVAL_TAG_RE.fullmatch(tag)]
    if not archival_tags:
        raise ValueError(
            f"ECR image {image} lacks a permanent archival tag (campaign-* or release-*); "
            f"found tags: {tags}"
        )
    return {
        "image": image,
        "repository": repository,
        "digest": digest,
        "all_tags": tags,
        "archival_tags": archival_tags,
    }
