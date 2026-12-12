# Example input formats

The [package input specification](../bdynets/inst/INPUT-FORMAT.md) defines the
ready-to-draw Flow, Speed and OD objects and shows how to call each plotter.
The road and trip reports prepare one of those objects from its source sample.
[Road traffic and trip examples](README.md#road-traffic-and-trips)

The aviation, electricity and jobs reports build their edge panels with
`network_data()` and `network_panel()`. Aviation and jobs join the edges to
geographic endpoint coordinates. Electricity passes schematic positions to
`network_layout()`. [Aviation, electricity and jobs examples](README.md#aviation-electricity-and-jobs) ·
[Network plotting without geographic coordinates](../bdynets/inst/INPUT-FORMAT.md#draw-a-network-without-geographic-coordinates)
