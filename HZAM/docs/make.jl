using Documenter
import HZAM
makedocs(
    sitename="HZAM",
    # link "Edit on GitHub" and source links to the public repository
    repo=Remotes.GitHub("jrfarley", "HZAM-2D"),
    format=Documenter.HTML(edit_link="main"),
    pages=[
        "Home" => "index.md"
        "Library" => [
            "hzam.md",
            "population.md",
            "mating.md",
            "data_analysis.md",
            "plot_data.md"
        ]
        "Manual" => [
            "manual_one_simulation.md",
            "manual_simulation_set.md"
        ]
    ]
)
