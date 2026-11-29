import java.nio.file.Files
import java.nio.file.FileSystems
import java.nio.file.Path
import java.util.concurrent.atomic.AtomicLong

import nextflow.processor.PublishDir
import nextflow.processor.TaskRun

class GuardedPublishDir extends PublishDir {
    private static final AtomicLong sequence = new AtomicLong()
    final Path staging

    GuardedPublishDir(Path staging) {
        this.staging = staging
    }

    @Override
    void apply(Set<Path> files, TaskRun task) {
        if (!(mode in [Mode.COPY, Mode.COPY_NO_FOLLOW])) {
            super.apply(files, task)
            return
        }

        // Let Nextflow resolve the pattern, saveAs and effective overwrite
        // policy (including its default for cached tasks). Only the actual
        // copy is deferred. Diagnostics still use the real params.outdir.
        Closure renameOutput = saveAs
        String copyMode = mode == Mode.COPY_NO_FOLLOW ? 'copyNoFollow' : 'copy'
        String canOverwrite = overwrite == false ? 'false' : 'true'
        saveAs = { String name ->
            def renamed = renameOutput ? renameOutput.call(name) : name
            if (!renamed)
                return null

            Path target = resolveDestination(renamed).normalize()
            if (target.fileSystem != FileSystems.default)
                throw new IllegalArgumentException('Guarded copying requires a local destination: ' + target)

            Path entry = Files.createDirectory(staging.resolve(String.format('%020d', sequence.incrementAndGet())))
            Files.writeString(entry.resolve('destination'), target.toString() + '\u0000')
            Files.writeString(entry.resolve('options'), copyMode + '\n' + canOverwrite + '\n')
            return entry.resolve('output')
        }
        mode = Mode.SYMLINK
        super.apply(files, task)
    }
}

Path staging = Path.of(System.getenv('OWNGENOME_PUBLISH_STAGING'))
PublishDir.metaClass.constructor = { -> new GuardedPublishDir(staging) }
if (!(PublishDir.create([path: staging]) instanceof GuardedPublishDir))
    throw new IllegalStateException('Could not install the guarded Nextflow publisher')
return true
