# Back up and uninstall OwnGenome

## What to keep

`GENOME_DIR` points to your OwnGenome data folder. Wait for any running analysis or scheduled re-check to finish before copying files.

- Keep each sample folder you want to save, such as `hg002/`. It holds the inputs stored there, reports, results, indexes and run logs.
- If you ran family analysis, keep the family results folder beside the sample folders in the output directory. Nextflow names it `family/` by default or uses the name you set with `--family_name`.
- Keep `pipeline_info/` if it exists. It holds the full run's Nextflow reports, traces and tool versions.
- Keep original inputs, custom settings and references, and any reports or run folders you saved elsewhere. If a file is a symbolic link, also save the file or folder it points to.
- Record the OwnGenome release you used. Keep the exact reference files used for any CRAM you save. Keep the database copies you used if you need those exact versions later.

If you use the live site, save its state folder to keep the live run history. The default is `.owngenome-live/` under `GENOME_DIR`. Save the folder you chose if you set `OWNGENOME_LIVE_STATE_DIR` or `--state-dir`. Keep these copies on private, encrypted storage. They can contain genome data and login details. [Live site](live-site.md)

## Data you can get again

Export `GENOME_DIR` in the shell where you run setup. On a fresh checkout, install `og` first with `./scripts/setup.sh --og`. From the checkout, run `bin/og setup install "$GENOME_DIR"` to replace the standard files below.

| Folder | What setup can replace |
| --- | --- |
| `reference/` | The standard reference genome, indexes and shared data. Run the same optional installers again if you added extra reference data. |
| `annotations/` | CADD, masked SpliceAI, REVEL and AlphaMissense scores. Run `bin/og setup install --annotation-scores "$GENOME_DIR"`. |
| `annotsv_annotations/` | Shared AnnotSV data. To fetch just this data, run `bin/og setup install --annotsv-data "$GENOME_DIR"`. |
| `clinvar/` | The ClinVar database and the files setup makes from it. Keep a copy if you need to preserve a past refresh. |
| `downloads/` | Setup's copies of the archives it downloads. Setup fetches what it needs when installed files are missing. An existing install can skip a download if its files are already in place. |
| `gnomad_mito/` | The gnomAD mitochondrial variant reference. |
| `hla/` | The standard HLA reference files. |
| `kir/` | The IPD-KIR database. Run `bin/og setup install --kir-data "$GENOME_DIR"`. |
| `pcgr_data/` and `vep_cache/` | The PCGR/CPSR data bundle and VEP caches. To fetch just these, run `bin/og setup install --clinical-data "$GENOME_DIR"`. |
| `prs_scores/` | The standard PGS Catalog scoring files. If you used the optional academic scores, run `bin/og setup install --prs-academic "$GENOME_DIR"` again. |
| `roh_af/` | The allele-frequency panel for the runs of homozygosity (ROH) step. |
| `somatic/` | GATK's somatic reference data. Run `bin/og setup install --somatic-data "$GENOME_DIR"`. |
| `tools/` | The standard tools fetched by setup, such as `pgsc_calc`. Run the same optional installers again if you added other tools. |

See the available installers in [Reference data setup](00-reference-setup.md). Save any files you put in these folders yourself. A download can change or go away, so keep a copy when you need to reproduce a run with the same data.

## Make and check a backup

Use an empty folder on a private, encrypted drive outside `GENOME_DIR`. In this example, replace the backup path and `hg002` with your own values. Add any other sample or family results folders you want to keep. Leave `pipeline_info` out of the command if the folder is absent.

By default, Nextflow keeps temporary task files in `<sample>/nextflow/work/`, which can be large. The archive below skips this folder. It still includes results that OwnGenome published as copies or hard links outside `work/`. Keep the work folder by removing the `--exclude` option if you plan to resume the run with `-resume`.

On Linux, if `shasum` is missing, use `sha256sum` and drop `-a 256` from each checksum command.

```bash
cd "/path/to/private-backup" && (
  umask 077
  tar --exclude='*/nextflow/work' -cf results.tar \
    -C "${GENOME_DIR:?Set GENOME_DIR first}" hg002 pipeline_info &&
    shasum -a 256 results.tar > results.tar.sha256
)
```

Keep `results.tar` and `results.tar.sha256` together. Save the other files listed above on the backup drive too. Run these checks from the backup folder.

```bash
shasum -a 256 -c results.tar.sha256 && tar -tf results.tar
```

Look for `results.tar: OK` and verify that the archive lists each folder and report you need. Before deleting the originals, restore a copy and open a report from it.

## Restore on this computer or another one

Run this from the backup folder. Choose a new, empty data folder so you can check the restored files before replacing anything. The example creates that folder and stops if it already exists.

```bash
export GENOME_DIR="/path/to/restored-data"
shasum -a 256 -c results.tar.sha256 &&
  mkdir -m 700 "$GENOME_DIR" &&
  tar -xf results.tar -C "$GENOME_DIR"
```

Open a restored HTML report in your browser. If you kept the live site state, copy it back to `.owngenome-live/` or the state folder you configured.

If you plan to run OwnGenome again, install the [requirements](getting-started.md#install-the-requirements) and check out the release you saved. Restore any custom references and inputs. Update paths in your settings and samplesheets if the files moved.

Export `GENOME_DIR` with the restored path in the shell you use for setup. Update any saved `GENOME_DIR` export with that path too. From the checkout, use the setup commands above to fetch missing data. In the same shell, run `bin/og setup check hg002` with your sample name.

## Uninstall OwnGenome

Verify your backup before removing anything. Stop any OwnGenome runs and close the live site. If you started it in a terminal, press Ctrl+C there. Setup creates no service or schedule. If you set one up, remove the matching entry before you delete the checkout.

- For the [live site systemd service](live-site.md#deploy-it-on-a-server), run `sudo systemctl disable --now owngenome-live.service`. Remove `/etc/systemd/system/owngenome-live.service` and run `sudo systemctl daemon-reload`.
- For the [scheduled re-check](recheck.md#checking-on-a-schedule) on Linux, run `systemctl --user disable --now owngenome-recheck.timer`. If a re-check is still running, wait for it to finish. Remove `owngenome-recheck.timer` and `owngenome-recheck.service` from `~/.config/systemd/user/` and run `systemctl --user daemon-reload`.
- For the [scheduled re-check](recheck.md#checking-on-a-schedule) on macOS, run `launchctl unload "$HOME/Library/LaunchAgents/org.owngenome.recheck.plist"` and remove that file.
- If you used cron, open `crontab -e` and delete only the OwnGenome entry.

### Remove the pinned Docker images

Run the following in Bash from the checkout you used. It lists the image references in `versions.env`, including optional images, and the local tags OwnGenome adds for digest pins. If you used more than one release, check the list for each release you used.

```bash
owngenome_images() {
  awk -F '"' '/^[A-Z0-9_]+_IMAGE="/ { print $2 }' versions.env |
    while IFS= read -r image; do
      case "$image" in
        *@sha256:*)
          name=${image%@*}
          case "${name##*/}" in
            *:*) name=${name%:*} ;;
          esac
          printf '%s\n' "localhost/pgp-pinned/${name//:/-}:sha256-${image##*:}"
          printf '%s\n' "${name}@${image#*@}"
          ;;
        *) printf '%s\n' "$image" ;;
      esac
    done
}
owngenome_images
```

Check the list for images used by other projects. If you share any, pick the references you can remove and pass each to `docker image rm --no-prune` by name. If you can remove the whole list, run this in the same shell. Docker reports any removal it cannot perform.

```bash
docker info >/dev/null && owngenome_images | while IFS= read -r image; do
  if docker image inspect "$image" >/dev/null 2>&1; then
    docker image rm --no-prune "$image"
  fi
done
```

As a last resort for disk space, `docker system prune -a` cleans up Docker across the machine. It can remove other projects' unused images, stopped containers, unused networks and build cache. Use it only if you intend that wider cleanup. [Docker system prune](https://docs.docker.com/reference/cli/docker/system/prune/)

### Remove the files and shell settings

Check the path to your data folder with `printf '%s\n' "$GENOME_DIR"`. The checkout is the `OwnGenome` folder that contains `bin/` and `scripts/`. After you check both paths, delete those folders if they contain only files you intend to remove. Leave any shared parent folder in place. In a terminal, replace both paths below and run the command from outside the two folders.

```bash
rm -r -- "/path/to/your/data" "/path/to/OwnGenome"
```

If you put the download cache (`OG_DOWNLOADS`), live site state or Nextflow work files elsewhere, delete their dedicated folders if you no longer need them. Delete the `export GENOME_DIR=...` line from the shell startup file where you added it, such as `~/.bashrc` or `~/.zshrc`. Run `unset GENOME_DIR` to clear it in the current shell.

If you installed Nextflow for OwnGenome alone, run `command -v nextflow` to find it. If you followed the install guide and it prints `/usr/local/bin/nextflow`, remove it with `sudo rm -- /usr/local/bin/nextflow`. If you used a package manager, uninstall Nextflow through that manager. You can also delete its cache at `~/.nextflow/` or the folder set by `NXF_HOME` if it was used only for OwnGenome.
