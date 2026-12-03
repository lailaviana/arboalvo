shinylive::export("meuapp", "docs")
file.create("docs/.nojekyll")
httpuv::runStaticServer("docs")

usethis::use_git()
usethis::use_github()
usethis::use_github_pages(branch = "master", path = "/docs")
