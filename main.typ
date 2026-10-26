#import "./lib.typ": ams-article, theorem, proof

#show: ams-article.with(
  title: [(Draft) The blog of Sesame-peanuts transcript-to-cell assignment],
  authors: (
    (
      name: "Luu Nam Dat",
      department: [SpatialX and AI],
      organization: [Bioturing],
      location: [Ho Chi Minh City, Vietnam],
      email: "dat.ln@bioturing.com",
    ),
  ),
  abstract: [],
  bibliography: bibliography("./biblio.bib"),
)

#include "./secs/01.typ"
#include "./secs/02.typ"
#include "./secs/03.typ"
#include "./secs/04.typ"

