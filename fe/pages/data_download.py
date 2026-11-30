from shlex import quote

import dash
from dash import html
import dash_bootstrap_components as dbc

from utils import fetch_release

dash.register_page(__name__, path="/data-download", name="Data download")


def layout(**_):
    release = fetch_release()
    if release:
        version = release["version"]
        download_url = release["download_url"]
        source = quote("rsync://" + download_url.removeprefix("https://"))
        destination = quote(f"./PerturbationCatalogue-{version}/")
        command = " \\\n  ".join(
            ("rsync -av --partial --progress", source, destination)
        )
        details = [
            html.P(f"Use rsync to mirror release {version} from EMBL-EBI FTP."),
            html.Pre(
                html.Code(command),
                className="bg-light border rounded p-3",
                tabIndex=0,
            ),
            html.P("Run the same command again to resume an interrupted transfer."),
            html.A("Browse the release on EMBL-EBI FTP", href=download_url),
        ]
    else:
        details = [html.P("Release information is currently unavailable.")]

    return dbc.Container(
        dbc.Card(
            dbc.CardBody(
                [html.H1("Data download", className="h3 card-title"), *details]
            )
        ),
        className="py-4",
    )
