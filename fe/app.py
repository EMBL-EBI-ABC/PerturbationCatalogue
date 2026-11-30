import dash
from dash import Input, Output, html
import dash_bootstrap_components as dbc
import os

import cookie_banner
import google_analytics
from utils import fetch_release

# Initialise the app.
app = dash.Dash(
    __name__,
    external_stylesheets=[
        dbc.themes.BOOTSTRAP,
        "https://cdn.jsdelivr.net/npm/bootstrap-icons/font/bootstrap-icons.css",
    ],
    suppress_callback_exceptions=True,
    use_pages=True,
    url_base_pathname="/perturbation-catalogue/",
)

# Import pages to ensure they are registered
from pages import api, about, data_download, dataset, targets, datasets

cookie_banner.register_callbacks(app)

# Inject Google Analytics scripts.
app.index_string = google_analytics.inject

app.title = "Perturbation Catalogue"

# Overall app layout.
app.layout = html.Div(
    [
        # Cookie banner.
        cookie_banner.store,
        cookie_banner.layout,
        html.Header(
            dbc.Container(
                [
                    html.Div(
                        [
                            html.A(
                                html.Img(
                                    src="/perturbation-catalogue/assets/2026-Final-Perturbation-Catalogue-Logo.png",
                                    alt="Perturbation Catalogue logo",
                                    className="header-logo-img",
                                ),
                                href="/perturbation-catalogue/",
                            ),
                            html.Span(id="release-version", className="header-release"),
                        ],
                        className="header-brand",
                    ),
                    html.Nav(
                        [
                            html.A(
                                "Targets",
                                href="/perturbation-catalogue/targets",
                                className="header-link",
                            ),
                            html.A(
                                "Datasets",
                                href="/perturbation-catalogue/datasets",
                                className="header-link",
                            ),
                            html.A(
                                "Data download",
                                href="/perturbation-catalogue/data-download",
                                className="header-link",
                            ),
                            html.A(
                                "API Documentation",
                                href=os.getenv(
                                    "PERTURBATION_CATALOGUE_BE",
                                    "https://perturbation-catalogue-be-november-prototype-959149465821.europe-west2.run.app",
                                )
                                + "/docs",
                                target="_blank",
                                className="header-link",
                            ),
                            html.A(
                                "About",
                                href="/perturbation-catalogue/about",
                                className="header-link",
                            ),
                            html.A(
                                "Request dataset",
                                href="https://pollunit.com/polls/zl6y1cje-smx6jikfvfwaw",
                                target="_blank",
                                className="header-link",
                            ),
                        ],
                        className="header-links",
                    ),
                ],
                fluid=True,
                className="header-content",
            ),
            className="app-header",
        ),
        html.Main(dash.page_container, className="app-main"),
        html.Footer(
            dbc.Container(
                html.Div(
                    [
                        html.Span(
                            "Perturbation Catalogue is funded by",
                            className="footer-text",
                        ),
                        html.Div(
                            [
                                html.A(
                                    href="https://www.ebi.ac.uk/",
                                    target="_blank",
                                    children=[
                                        html.Img(
                                            src="/perturbation-catalogue/assets/embl-ebi-logo.png",
                                            alt="EMBL-EBI logo",
                                        )
                                    ],
                                ),
                                html.Span("and"),
                                html.A(
                                    href="https://www.opentargets.org/",
                                    target="_blank",
                                    children=[
                                        html.Img(
                                            src="/perturbation-catalogue/assets/open-targets-logo.png",
                                            alt="Open Targets logo",
                                        )
                                    ],
                                ),
                            ],
                            className="footer-logos",
                        ),
                    ],
                    className="footer-content",
                ),
                fluid=True,
            ),
            className="app-footer",
        ),
    ],
    className="app-shell",
)


@app.callback(Output("release-version", "children"), Input("release-version", "id"))
def show_release_version(_):
    release = fetch_release()
    return f"Release {release['version']}" if release else None


# Expose the server variable for Gunicorn.
server = app.server


if __name__ == "__main__":
    app.run(debug=True)
