"""Build and query the knowledge graph from validated model cards."""

from typing import Any

import networkx as nx

from furnace_sub1.model_library import ModelCard


def build_graph(cards: dict[str, ModelCard]) -> nx.DiGraph:
    graph = nx.DiGraph()
    for model_id, card in cards.items():
        model = f"model:{model_id}"
        graph.add_node(model, kind="model", label=card["name"], version=card["version"], model_id=model_id)
        for furnace in card["applicability"]["furnaces"]:
            furnace_node = f"furnace:{furnace}"
            graph.add_node(furnace_node, kind="furnace", label=furnace)
            graph.add_edge(model, furnace_node, relation="适用于")
        for group in ("inputs", "outputs"):
            for key, port in card[group].items():
                quantity = f"quantity:{key}"
                metadata = {"kind": "quantity", "label": port["label"], "unit": port.get("unit"), "key": key}
                if quantity in graph and graph.nodes[quantity] != metadata:
                    raise ValueError(f"端口 {key} 的物理量或单位在模型卡之间不一致")
                graph.add_node(quantity, **metadata)
                if group == "inputs":
                    graph.add_edge(quantity, model, relation="输入给")
                else:
                    graph.add_edge(model, quantity, relation="输出")
        for required_model in card["required_models"]:
            graph.add_edge(model, f"model:{required_model}", relation="依赖")
        for reference in card["references"]:
            paper = f"paper:{reference['url']}"
            graph.add_node(paper, kind="publication", label=reference["title"], url=reference["url"])
            graph.add_edge(model, paper, relation="文献依据", locator=reference["locator"])
    return graph


def find_models(
    graph: nx.DiGraph, *, furnace: str, quantity: str, unit: str | None = None,
) -> list[dict[str, Any]]:
    """Return models whose graph edges match the furnace and output quantity."""
    furnace_node = f"furnace:{furnace}"
    if furnace_node not in graph:
        return []

    matches = []
    for candidate in sorted(graph.predecessors(furnace_node)):
        if graph.edges[candidate, furnace_node]["relation"] != "适用于":
            continue
        for _, target, edge in graph.out_edges(candidate, data=True):
            port = graph.nodes[target]
            if edge["relation"] != "输出" or port["label"] != quantity:
                continue
            if unit is not None and port["unit"] != unit:
                continue
            dependencies = [
                node for node in graph.successors(candidate) if graph.edges[candidate, node]["relation"] == "依赖"
            ]
            sources = [
                {
                    "model": graph.nodes[model]["label"],
                    "title": graph.nodes[paper]["label"],
                    "url": graph.nodes[paper]["url"],
                    "locator": attributes["locator"],
                }
                for model in (candidate, *dependencies)
                for _, paper, attributes in graph.out_edges(model, data=True)
                if attributes["relation"] == "文献依据"
            ]
            matches.append({
                "model_id": graph.nodes[candidate]["model_id"],
                "version": graph.nodes[candidate]["version"],
                "model_node": candidate,
                "quantity_node": target,
                "furnace_node": furnace_node,
                "dependency_nodes": dependencies,
                "references": sources,
            })
    return matches


def record_run(graph: nx.DiGraph, run: dict[str, Any], *, manifest_path: str) -> None:
    """Attach a run and its effective inputs to the versioned model in the graph."""
    model = f"model:{run['model_id']}"
    if graph.nodes[model]["version"] != run["version"]:
        raise ValueError("运行记录与图谱中的模型版本不一致")
    node = f"run:{run['run_id']}"
    graph.add_node(
        node, kind="run", label=run["run_id"], version=run["version"],
        inputs=run["inputs"].copy(), manifest=manifest_path,
    )
    graph.add_edge(node, model, relation="调用模型")
