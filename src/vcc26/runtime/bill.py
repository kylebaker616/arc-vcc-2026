"""Proposed RunPod bill from the published price card. Does not provision."""

from __future__ import annotations

from collections.abc import Mapping
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path
from typing import Any

import yaml

from vcc26.errors import VCCError

PRICE_CARD = Path("configs/runtime/runpod_price_card.yaml")
HOURS_PER_DAY = 24


def load_price_card(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as handle:
        card = yaml.safe_load(handle)
    if not isinstance(card, dict):
        raise VCCError("price card must be a mapping")
    if card.get("quote") is not False:
        raise VCCError("price card must say it is not a checkout quote")
    return card


def project_bill(card: Mapping[str, Any]) -> dict[str, Any]:
    """Project the C03 worker and a later gate envelope that is not authorized."""

    proposal = card["proposal"]
    if proposal.get("spot") is not False:
        raise VCCError("spot or preemptible pods are not in the C03 proposal")
    hours_per_month = Decimal(str(card["hours_per_month"]))
    preferred = _sku(card, proposal["gpu"], proposal["cloud"])
    fallback_spec = card["fallback_if_preferred_listing_lacks_ram"]
    fallback = _sku(card, fallback_spec["gpu"], fallback_spec["cloud"])
    storage_hours = int(proposal["storage_days"]) * HOURS_PER_DAY
    network_gb = int(proposal["network_volume_gb"])
    container_gb = int(proposal["container_disk_gb"])
    pod_volume_gb = int(proposal["pod_volume_gb"])
    network_rate = _network_rate(card, proposal["network_tier"])
    container_rate = _decimal(card["storage"]["container_disk_running_usd_per_gb_month"])
    scenarios = {
        "c03_bootstrap": _scenario(
            name="c03_bootstrap",
            gpu=preferred,
            gpu_hours=int(proposal["bootstrap_gpu_hours"]),
            storage_hours=storage_hours,
            hours_per_month=hours_per_month,
            network_gb=network_gb,
            network_rate=network_rate,
            container_gb=container_gb,
            container_rate=container_rate,
            authorized=False,
            note=(
                "One bootstrap hour plus the network volume kept for the stated "
                "storage window. Deploy only after the owner approves the live UI price."
            ),
        ),
        "network_volume_full_month_plus_one_gpu_hour": _scenario(
            name="network_volume_full_month_plus_one_gpu_hour",
            gpu=preferred,
            gpu_hours=int(proposal["bootstrap_gpu_hours"]),
            storage_hours=int(hours_per_month),
            hours_per_month=hours_per_month,
            network_gb=network_gb,
            network_rate=network_rate,
            container_gb=container_gb,
            container_rate=container_rate,
            authorized=False,
            note="Storage keeps billing after the pod is stopped, until the volume is deleted.",
        ),
        "idle_pod_left_running": _scenario(
            name="idle_pod_left_running",
            gpu=preferred,
            gpu_hours=int(proposal["idle_pod_hours_warning"]),
            storage_hours=int(proposal["idle_pod_hours_warning"]),
            hours_per_month=hours_per_month,
            network_gb=network_gb,
            network_rate=network_rate,
            container_gb=container_gb,
            container_rate=container_rate,
            authorized=False,
            note="Cost if the pod is left running with no workload. Scripts do not do this.",
        ),
        "later_gate_not_authorized": _scenario(
            name="later_gate_not_authorized",
            gpu=preferred,
            gpu_hours=int(proposal["later_gate_gpu_hours_not_authorized"]),
            storage_hours=storage_hours,
            hours_per_month=hours_per_month,
            network_gb=network_gb,
            network_rate=network_rate,
            container_gb=container_gb,
            container_rate=container_rate,
            authorized=False,
            note="Informational envelope for later steps. C03 does not authorize those hours.",
        ),
        "fallback_4090_if_3090_lacks_host_ram": _scenario(
            name="fallback_4090_if_3090_lacks_host_ram",
            gpu=fallback,
            gpu_hours=int(proposal["bootstrap_gpu_hours"]),
            storage_hours=storage_hours,
            hours_per_month=hours_per_month,
            network_gb=network_gb,
            network_rate=network_rate,
            container_gb=container_gb,
            container_rate=container_rate,
            authorized=False,
            note=(
                "Use only when every RTX 3090 listing is under the host-RAM minimum. "
                "A cheaper card with too little RAM is rejected."
            ),
        ),
    }
    return {
        "quote": False,
        "source_url": card["source_url"],
        "source_page_updated": card["source_page_updated"],
        "captured_on": card["captured_on"],
        "currency": "USD",
        "hours_per_month": int(hours_per_month),
        "preferred_sku": {
            "gpu": preferred["name"],
            "vram_gb": preferred["vram_gb"],
            "cloud": proposal["cloud"],
            "gpu_usd_per_hour": preferred["usd_per_hour"],
            "host_ram_gb_min": int(proposal["host_ram_gb_min"]),
            "host_ram_usd_per_hour": "0.00",
            "host_ram_billing": "included_in_pod_hour",
            "vcpus_min": int(proposal["vcpus_min"]),
            "vcpu_usd_per_hour": "0.00",
            "vcpu_billing": "included_in_pod_hour",
            "spot": False,
            "reject_if_host_ram_gb_below": int(proposal["host_ram_gb_min"]),
            "reject_if_vcpus_below": int(proposal["vcpus_min"]),
        },
        "storage": {
            "network_volume_gb": network_gb,
            "network_tier": proposal["network_tier"],
            "network_usd_per_gb_month": _money(network_rate),
            "network_usd_per_hour": _money(network_rate * Decimal(network_gb) / hours_per_month),
            "network_bills_while_pod_stopped": True,
            "container_disk_gb": container_gb,
            "container_disk_usd_per_gb_month_running": _money(container_rate),
            "pod_volume_gb": pod_volume_gb,
            "pod_volume_usd": "0.00",
            "where_training_data_lives": "network_volume",
        },
        "scenarios": scenarios,
        "projected_c03_total_usd": scenarios["c03_bootstrap"]["total_usd"],
        "agent_may_provision": False,
        "checkout_required": (
            "Compare this card with the live RunPod UI. Record the actual GPU hour, "
            "host RAM, vCPU count, and storage price, then provision the pod and the "
            "network volume there. An agent does not create the pod or pay."
        ),
    }


def _sku(card: Mapping[str, Any], gpu_key: str, cloud: str) -> dict[str, Any]:
    gpu = card["gpus"][gpu_key]
    field = f"{cloud}_usd_per_hour"
    if field not in gpu:
        raise VCCError(f"price card has no {field} for {gpu_key}")
    return {
        "key": gpu_key,
        "name": gpu["name"],
        "vram_gb": int(gpu["vram_gb"]),
        "cloud": cloud,
        "usd_per_hour": _money(_decimal(gpu[field])),
        "rate": _decimal(gpu[field]),
    }


def _network_rate(card: Mapping[str, Any], tier: str) -> Decimal:
    storage = card["storage"]
    key = {
        "standard_under_1tb": "network_standard_under_1tb_usd_per_gb_month",
        "standard_over_1tb": "network_standard_over_1tb_usd_per_gb_month",
        "high_performance": "network_high_performance_usd_per_gb_month",
    }.get(tier)
    if key is None:
        raise VCCError(f"unknown network tier {tier}")
    return _decimal(storage[key])


def _scenario(
    *,
    name: str,
    gpu: Mapping[str, Any],
    gpu_hours: int,
    storage_hours: int,
    hours_per_month: Decimal,
    network_gb: int,
    network_rate: Decimal,
    container_gb: int,
    container_rate: Decimal,
    authorized: bool,
    note: str,
) -> dict[str, Any]:
    gpu_cost = gpu["rate"] * Decimal(gpu_hours)
    network_cost = network_rate * Decimal(network_gb) * Decimal(storage_hours) / hours_per_month
    container_cost = container_rate * Decimal(container_gb) * Decimal(gpu_hours) / hours_per_month
    total = gpu_cost + network_cost + container_cost
    return {
        "name": name,
        "authorized": authorized,
        "gpu": gpu["name"],
        "cloud": gpu["cloud"],
        "gpu_hours": gpu_hours,
        "gpu_usd_per_hour": gpu["usd_per_hour"],
        "gpu_usd": _money(gpu_cost),
        "host_ram_usd": "0.00",
        "vcpu_usd": "0.00",
        "storage_hours": storage_hours,
        "network_volume_usd": _money(network_cost),
        "container_disk_usd": _money(container_cost),
        "pod_volume_usd": "0.00",
        "total_usd": _money(total),
        "note": note,
    }


def _decimal(value: object) -> Decimal:
    return Decimal(str(value))


def _money(amount: Decimal) -> str:
    cents = (amount * Decimal(100)).quantize(Decimal("1"), rounding=ROUND_HALF_UP)
    whole = int(cents)
    sign = "-" if whole < 0 else ""
    whole = abs(whole)
    return f"{sign}{whole // 100}.{whole % 100:02d}"
