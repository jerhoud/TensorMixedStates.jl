# Checkpointing a running simulation: the commit, a point it can be resumed from, when a
# checkpoint is due or a stop requested, how a commit is written, in two generations so that a
# crash always leaves one whole, and how it is read back.

"""
    checkpoint_file_version

the layout version of a checkpoint; `load_checkpoint` refuses a checkpoint of another one
"""
const checkpoint_file_version = 7

"""
    samples_file_version

the layout version of the files a run with samples keeps once it ends, `branch.h5`, `merged.jls`
and those of `pending`, apart from the checkpoints: a later TensorMixedStates reads them while it
can. Raise it with any change of `write_commit`, of the marks or of the rows these files serialize.
"""
const samples_file_version = 2

# the versions of the files of the samples this one reads: version 1 has no third moments in the
# sums of `merged.jls`, read as unknown, see `RowSum`
const samples_file_versions_read = ("1", "2")

# the line naming what wrote a file of the samples, see check_written
written_by() = "TensorMixedStates $samples_file_version Julia $VERSION version " *
               "$(pkgversion(TensorMixedStates))"

# the version of TensorMixedStates that wrote `file`, whose first line is `line`; refused when this
# one cannot read it
function check_written(file::String, line::AbstractString)
    w = split(line)
    if length(w) ≠ 6 || w[1] ≠ "TensorMixedStates" || !(w[2] in samples_file_versions_read)
        error("$file has the layout of another version of TensorMixedStates: go on with the " *
              "versions that wrote it, as the log of the run names them")
    end
    v = VersionNumber(w[4])
    if (v.major, v.minor) ≠ (VERSION.major, VERSION.minor)
        error("$file was written by Julia $v and TensorMixedStates $(w[6]): go on with Julia " *
              "$(v.major).$(v.minor), as juliaup and the Manifest.toml of the project give it")
    end
    return VersionNumber(w[6])
end

"""
    Commit(sample, phase, step, last, phase_time, time, state, values, marks)

a point a simulation can be resumed from, taken once everything the uninterrupted run writes
before that point is written: a checkpoint writes a commit and nothing else, so that it holds the
state, the counts and the outputs of one moment.

- `sample`: the sample being run, see `Realizations`, 0 before the samples and without them
- `phase`: the index of the phase to run or to go on with, one past the last once they are done,
  in the phases of the sample
- `step`: the steps of that phase done
- `last`: whether the phase ended with that step, the commit holding its result
- `phase_time`: the time that phase started from, from which its steps count
- `time`, `state`: the time and the state reached, `nothing` before a phase has made one
- `values`: the values of the simulation, its named states and its generator, see `Simulation`
- `marks`: how far each destination had got, see `resume_marks`
"""
struct Commit
    sample::Int
    phase::Int
    step::Int
    last::Bool
    phase_time::Number
    time::Number
    state::Union{Nothing, AbstractState}
    values::Dict{Symbol, Any}
    marks::Dict{Destination, Any}
end

"""
    committed_values(values)

the values of a simulation as a commit keeps them: a dictionary of its own, and a copy of the
generator, which the steps after the commit advance
"""
committed_values(values::AbstractDict) =
    Dict{Symbol, Any}(k => v isa AbstractRNG ? copy(v) : v for (k, v) in values)

"""
    Checkpointer(dir, seed; interval = 0, max_time = Inf, main = "")

the checkpointing of a run: its directory, empty for a run without one, which writes no
checkpoint, the directory of the simulation for a part of it, whose file `stop` stops it as
well, empty otherwise, the seed of its generator, which a checkpoint keeps, the seconds between
two checkpoints, zero for none but those of a stop, and the deadline after which the run stops;
the last commit, the commit the checkpoint on the disk holds and which of the two generations of
state files it names, 0 for none
"""
mutable struct Checkpointer
    dir::String
    main::String
    seed::Integer
    interval::Float64
    deadline::Float64
    next::Float64
    last::Union{Nothing, Commit}
    written::Union{Nothing, Commit}
    generation::Int
end

Checkpointer(dir::String, seed::Integer; interval::Real = 0, max_time::Real = Inf,
             main::String = "") =
    Checkpointer(dir, main, seed, interval, max_time == Inf ? Inf : time() + max_time,
                 interval ≤ 0 ? Inf : time() + interval, nothing, nothing, 0)

"""
    resume!(c, commit, generation)

set the checkpointing `c` to resume from `commit`, on the disk in the generation `generation`, as
`load_checkpoint` reads them
"""
function resume!(c::Checkpointer, commit::Commit, generation::Int)
    c.last = commit
    c.written = commit
    c.generation = generation
    return c
end

"""
    keeps_checkpoints(c)

whether the run writes checkpoints besides those of a stop: periodic ones, or one is on the disk
already, which then has to follow the run to its end
"""
keeps_checkpoints(c::Checkpointer) = c.interval > 0 || c.generation ≠ 0

"""
    stop_requested(c)

whether the run should stop now: its deadline is past, or the file `stop` is in its directory or,
for a part, in that of the simulation
"""
stop_requested(c::Checkpointer) =
    time() ≥ c.deadline || any(d -> !isempty(d) && isfile(joinpath(d, "stop")), (c.dir, c.main))

"""
    checkpoint_due(c)

whether a periodic checkpoint is due
"""
checkpoint_due(c::Checkpointer) = c.interval > 0 && time() ≥ c.next

"""
    checkpoint_json(dir)
    state_file(generation)

the file of a checkpoint that names its generation and the state file of a generation, 1 or 2
"""
checkpoint_json(dir::String) = joinpath(dir, "checkpoint.json")

state_file(g::Int) = "checkpoint-$g.h5"

"""
    checkpoint_files

the files a checkpoint writes in the directory of a simulation
"""
const checkpoint_files = ("checkpoint.json", "checkpoint.json.tmp", state_file(1), state_file(2))

"""
    sample_files

the files a simulation with samples writes in its directory besides, see `Parts.jl`
"""
const sample_files = ("branch.h5", "branch.h5.tmp", "queue.json", "queue.json.tmp", "merged.jls",
                      "merged.jls.tmp")

"""
    relative(d, dir)
    rooted(d, dir)

the destination `d` with the path of a file of the directory `dir` made relative to it, and
back, so that a checkpoint still resumes once the directory has moved
"""
relative(d::TextFile, dir::String) = TextFile(relative(d.path, dir), d.format)
relative(d::JsonFile, dir::String) = JsonFile(relative(d.path, dir))
relative(path::String, dir::String) =
    startswith(path, joinpath(dir, "")) ? relpath(path, dir) : path
relative(d::Averaged, dir::String) = Averaged(relative(d.inner, dir))
relative(d::EachSample, dir::String) = EachSample(relative(d.inner, dir))
relative(d, _) = d

rooted(d::TextFile, dir::String) = TextFile(rooted(d.path, dir), d.format)
rooted(d::JsonFile, dir::String) = JsonFile(rooted(d.path, dir))
rooted(path::String, dir::String) = isabspath(path) ? path : normpath(joinpath(dir, path))
rooted(d::Averaged, dir::String) = Averaged(rooted(d.inner, dir))
rooted(d::EachSample, dir::String) = EachSample(rooted(d.inner, dir))
rooted(d, _) = d

"""
    state_name(name)

the name in a state file of the value `name` that is a state
"""
state_name(name::Symbol) = "value $name"

"""
    sync_file(path)

wait until what was written in the file `path` is on the disk, which the system may otherwise
keep in memory for a while after the file is closed, for a power cut to lose. Julia has no
function for it, `fsync` is called; nothing is done on Windows.
"""
function sync_file(path::String)
    if !Sys.iswindows()
        open(path) do io
            systemerror("fsync of $path", ccall(:fsync, Cint, (Cint,), fd(io)) ≠ 0)
        end
    end
    return nothing
end

"""
    write_commit(file, k, dir, seed)

write the commit `k` of a run in the directory `dir` with the seed `seed` to the state file
`file`, made anew: its state and the values that are states saved as states, the rest serialized
"""
function write_commit(file::String, k::Commit, dir::String, seed::Integer)
    rm(file; force = true)
    # none before the first state, or after a CopyState that moved it away
    if !isnothing(k.state)
        save_state(file, "state", k.state)
    end
    rest = Dict{Symbol, Any}()
    for (name, v) in k.values
        if v isa AbstractState
            save_state(file, state_name(name), v)
        else
            rest[name] = v
        end
    end
    io = IOBuffer()
    marks = Dict{Destination, Any}(relative(d, dir) => kept(m) for (d, m) in k.marks)
    serialize(io, (; seed, k.sample, k.phase, k.step, k.last, k.phase_time, k.time, values = rest,
                   states = [ name for (name, v) in k.values if v isa AbstractState ], marks))
    # the file made here when no state was saved there
    h5open(file, "cw") do f
        f["commit"] = take!(io)
    end
    return nothing
end

"""
    write_checkpoint(c)

write the last commit down. Its state and the values that are states go to whichever of
`checkpoint-1.h5` and `checkpoint-2.h5` the checkpoint on the disk does not name, with the rest
of the commit serialized, and `checkpoint.json`, which names it, is renamed into place last, so
that a crash at any point leaves the previous checkpoint or this one, whole. Both are synced to
the disk before the rename, so that a power cut does too, but on Windows. Nothing is written
without a directory or for a commit already on the disk. It returns the state file written,
`nothing` when nothing is.
"""
function write_checkpoint(c::Checkpointer)
    k = c.last
    if isempty(c.dir) || isnothing(k) || k === c.written
        c.next = time() + c.interval
        return nothing
    end
    g = c.generation == 1 ? 2 : 1
    file = joinpath(c.dir, state_file(g))
    # the files of a part named relative to the directory of the simulation, where they are
    write_commit(file, k, isempty(c.main) ? c.dir : c.main, c.seed)
    tmp = checkpoint_json(c.dir) * ".tmp"
    open(tmp, "w") do f
        JSON.print(f, Dict("version" => checkpoint_file_version, "julia" => string(VERSION),
                           "seed" => string(c.seed), "sample" => k.sample, "phase" => k.phase,
                           "step" => k.step, "time" => string(k.time),
                           "state" => state_file(g)))
    end
    # on the disk before checkpoint.json names them: a power cut could otherwise leave it naming
    # a state file the system had not written yet, or empty, the other generation removed
    sync_file(file)
    sync_file(tmp)
    # at once, where the mv of Julia 1.10 removes checkpoint.json before renaming
    Base.Filesystem.rename(tmp, checkpoint_json(c.dir))
    # before the other generation goes: a checkpoint written again after an interrupt there goes
    # over that one, not over the one checkpoint.json names
    c.generation = g
    c.written = k
    rm(joinpath(c.dir, state_file(3 - g)); force = true)
    c.next = time() + c.interval
    return file
end

"""
    has_checkpoint(dir)

whether the directory holds a checkpoint
"""
has_checkpoint(dir::String) = isfile(checkpoint_json(dir))

"""
    read_commit(file, dir)

the commit the state file `file` of the directory `dir` holds, see `write_commit`, and the seed
it was written with
"""
function read_commit(file::String, dir::String)
    k = h5open(f -> deserialize(IOBuffer(read(f["commit"]))), file, "r")
    values = Dict{Symbol, Any}(k.values)
    for name in k.states
        values[name] = load_state(file, state_name(name))
    end
    marks = Dict{Destination, Any}(rooted(d, dir) => m for (d, m) in k.marks)
    state = h5open(f -> haskey(f, "state"), file, "r") ? load_state(file, "state") : nothing
    return (Commit(k.sample, k.phase, k.step, k.last, k.phase_time, k.time, state, values, marks),
            k.seed)
end

"""
    load_checkpoint(dir, root = dir)

the commit of the checkpoint of `dir`, its files named relative to `root`, the directory of the
simulation for a part of it, the generation of its state file and the seed of the generator of
the run. A checkpoint of
another layout, or written by another minor version of Julia, whose serialization may differ,
is refused.
"""
function load_checkpoint(dir::String, root::String = dir)
    meta = JSON.parsefile(checkpoint_json(dir))
    # for a part, its sample alone is lost
    over = dir == root ? "start the simulation over" :
           "remove the checkpoint files of $dir to run its sample again"
    if meta["version"] ≠ checkpoint_file_version
        error("the checkpoint of $dir has the layout $(meta["version"]) of another version of " *
              "TensorMixedStates: $over")
    end
    v = VersionNumber(meta["julia"])
    if (v.major, v.minor) ≠ (VERSION.major, VERSION.minor)
        error("the checkpoint of $dir was written by Julia $v: resume it with Julia " *
              "$(v.major).$(v.minor), or $over")
    end
    file = joinpath(dir, meta["state"])
    if !isfile(file)
        error("the checkpoint of $dir names the state file $(meta["state"]), which is missing")
    end
    commit, seed = read_commit(file, root)
    return (commit, meta["state"] == state_file(2) ? 2 : 1, seed)
end

"""
    write_branch(dir, k, seed)
    read_branch(dir)

write the commit `k` of the branch point of the samples to the file `branch.h5` of the directory
`dir`, see `write_commit`, renamed into place once on the disk, so that a crash leaves no part of
it; and read it back with its seed, see `read_commit`
"""
function write_branch(dir::String, k::Commit, seed::Integer)
    file = joinpath(dir, "branch.h5")
    tmp = file * ".tmp"
    write_commit(tmp, k, dir, seed)
    h5open(f -> f["written_by"] = written_by(), tmp, "r+")
    sync_file(tmp)
    Base.Filesystem.rename(tmp, file)
    return nothing
end

function read_branch(dir::String)
    branch_version(dir)
    return read_commit(joinpath(dir, "branch.h5"), dir)
end

"""
    branch_version(dir)

the version of TensorMixedStates that wrote the branch point of the samples of the directory
`dir`, refused when this one cannot read it, see `check_written`
"""
function branch_version(dir::String)
    file = joinpath(dir, "branch.h5")
    if !isfile(file)
        error("the file branch.h5 the samples of $dir start from is missing")
    end
    line = h5open(f -> haskey(f, "written_by") ? read(f["written_by"]) : "", file, "r")
    return check_written(file, line)
end

"""
    write_serialized(file, x)
    read_serialized(file)

write `x` serialized to `file`, after a line naming what wrote it, see `written_by`, renamed into
place once on the disk, so that a crash leaves no part of it; and read it back, refused when this
version cannot, see `check_written`
"""
function write_serialized(file::String, x)
    tmp = file * ".tmp"
    open(tmp, "w") do io
        println(io, written_by())
        serialize(io, x)
    end
    sync_file(tmp)
    Base.Filesystem.rename(tmp, file)
    return nothing
end

function read_serialized(file::String)
    open(file) do io
        check_written(file, readline(io))
        return deserialize(io)
    end
end

"""
    write_merged(dir, samples, marks)
    read_merged(dir)

write the merge of the samples of the simulation of directory `dir` to its file `merged.jls`:
the samples merged, 1 to `samples`, and the marks of its destinations, as a commit holds them,
see `Commit`; and read it back, `samples => marks`
"""
write_merged(dir::String, samples::Int, marks::AbstractDict) =
    write_serialized(joinpath(dir, "merged.jls"),
                     samples => Dict{Destination, Any}(relative(d, dir) => kept(m)
                                                       for (d, m) in marks))

# the version of TensorMixedStates that last merged samples into `dir`, see `check_written`
function merged_version(dir::String)
    file = joinpath(dir, "merged.jls")
    return open(io -> check_written(file, readline(io)), file)
end

function read_merged(dir::String)
    samples, marks = read_serialized(joinpath(dir, "merged.jls"))
    return samples => Dict{Destination, Any}(rooted(d, dir) => m for (d, m) in marks)
end

"""
    pending_file(dir, sample)
    write_pending(dir, sample, records)
    read_pending(dir, sample)

the file of the directory `dir` of a simulation holding the rows of a sample ended and not merged
yet, the rows a part took, see `take_records!`, written there, and read back
"""
pending_file(dir::String, sample::Int) = joinpath(dir, "pending", "sample-$sample")

function write_pending(dir::String, sample::Int, records::AbstractVector)
    mkpath(joinpath(dir, "pending"))
    write_serialized(pending_file(dir, sample),
                     [ relative(d, dir) => rows for (d, rows) in records ])
    return nothing
end

read_pending(dir::String, sample::Int) =
    [ rooted(d, dir) => rows for (d, rows) in read_serialized(pending_file(dir, sample)) ]
