module SGCRNAs
    using Dates
    using Printf
    using CSV, DataFrames
    using KrylovKit
    using StatsBase
    using LinearAlgebra, Statistics, MultivariateStats, Distributions, KernelDensity
    using HypothesisTests, MultipleTesting
    using ParallelKMeans, Clustering
    using Random, UMAP
    using NetworkLayout, GraphPlot, Graphs, Colors
    using Compose, CairoMakie, Fontconfig

    ##### get rank of element #####
    function ElmRank(arr::Vector, reverse_order::Bool)
        sorted_indices = sortperm(arr, rev=reverse_order)
        sorted_arr = arr[sorted_indices]
        ranks = similar(arr)

        rank = 1
        for i in 1:length(arr)
            if i > 1 && sorted_arr[i] != sorted_arr[i - 1]
                rank = i
            end
            ranks[sorted_indices[i]] = rank
        end

        return ranks
    end
    ##### get rank of element #####

    ##### correlation & gradient matrix calculation #####
    """
    # arguments
    - gene::Vector: gene name list
    - data::Matrix: gene expression matrix
    - threshold::Float64: value for remove genes with more than a certain number of zeros; default: 0.5
    - mode::Symbol: mode of measurement errors elimination
      - :NONE -> measurement error is not considered (Select this option when there are sufficient number of samples; Default)
      - :LESS -> defined as the value below the mode
      - :SIGMA -> defined as the value below the 2σ(mode is considered as σ)
      - :FTEST -> defined as the value below the significantly different from the mode by pval
    - bin_size::Float64: histogram bin size used to determine measurement error when mode is other than :NONE; default: 0.01
    - pval::Float64: p-value for determining measurement error using :FTEST & Statistical tests of correlation coefficients; default: 0.05
    - power::Float64: Power in statistical tests of correlation coefficients; default: 0.8
    # returns
    - cor_data: correlation matrix
    - grad_data: gradient matrix
    """
    function CGM(gene::Vector, data::Matrix;
        threshold::Float64=0.5,
        mode::Symbol=:NONE,
        bin_size::Float64=0.01,
        pval::Float64=0.05,
        power::Float64=0.8,
    )
        sample_count = size(data, 2)

        # Remove genes with more than a certain number of zeros
        zero_counts = map(x -> sum(x .== 0.0), eachrow(data))
        filtered_genes = gene[zero_counts .< sample_count * threshold]
        filtered_data = data[zero_counts .< sample_count * threshold, :]

        # Eliminates measurement errors
        if mode != :NONE
            # Get the mode of the coefficient of variation
            cv_values = map(x -> std(x, corrected=false), eachrow(filtered_data)) ./ map(mean, eachrow(filtered_data))
            frequency_curve = pdf(kde(cv_values), [0.0:bin_size:ceil(maximum(cv_values))])[1]
            cv_mode = bin_size * (argmax(frequency_curve) - 1)

            # plot frequency_curve
            xs = collect(0.0:bin_size:ceil(maximum(cv_values)))
            f = Figure(size = (1300, 400))
            ax1 = Axis(f[1, 1], title = ":LESS", ylabel="probability density", xautolimitmargin=(0.0f0, 0.0f0), yautolimitmargin=(0.0f0, 0.0f0))
            ax2 = Axis(f[1, 2], title = ":SIGMA", xautolimitmargin=(0.0f0, 0.0f0), yautolimitmargin=(0.0f0, 0.0f0), yticklabelsvisible=false)
            ax3 = Axis(f[1, 3], title = ":FTEST", xautolimitmargin=(0.0f0, 0.0f0), yautolimitmargin=(0.0f0, 0.0f0), yticklabelsvisible=false)
            linkyaxes!(ax1, ax2)
            linkyaxes!(ax1, ax3)
            hidespines!(ax1, :t, :r)
            hidespines!(ax2, :t, :r)
            hidespines!(ax3, :t, :r)
            hidedecorations!(ax1, label=false, ticklabels=false, ticks=false)
            hidedecorations!(ax2, label=false, ticklabels=false, ticks=false)
            hidedecorations!(ax3, label=false, ticklabels=false, ticks=false)
            barplot!(ax1, xs, frequency_curve, color=[x <= cv_mode ? "red" : "blue" for x in xs], gap=0)
            barplot!(ax2, xs, frequency_curve, color=[x <= cv_mode*2 ? "red" : "blue" for x in xs], gap=0)
            barplot!(ax3, xs, frequency_curve, color=[x <= cv_mode*sqrt(quantile(FDist(sample_count-1, sample_count-1), 1 - pval)) ? "red" : "blue" for x in xs], gap=0)
            Label(f[end+1, :], text="standard deviation")
            CairoMakie.save("freqCurve.png", f)

            if mode == :LESS
                # Remove cv_mode and below
            elseif mode == :SIGMA
                # Assume cv_mode as σ and remove 2σ
                cv_mode *= 2
            elseif mode == :FTEST
                # Delete cv that is below the significance level in F test
                cv_mode *= sqrt(quantile(FDist(sample_count-1, sample_count-1), 1 - pval))
            end

            filtered_genes = filtered_genes[cv_values .> cv_mode]
            filtered_data = filtered_data[cv_values .> cv_mode, :]
        end

        # Calculate covariance and standard deviation
        averages = map(mean, eachrow(filtered_data))
        deviations = filtered_data .- averages
        covariance = (deviations * deviations')
        row_norms = map(x -> sqrt(sum(x .^ 2)), eachrow(deviations))
        # Calculate correlation coefficients in batches
        cor_matrix = covariance ./ (row_norms * row_norms')
        # Calculate gradients in batches
        variance_values = map(x -> sum(x .^ 2), eachrow(deviations))
        gene_count = length(variance_values)
        variance_matrix = zeros(gene_count, gene_count)
        for i in 1:gene_count
            variance_matrix[i, 1:i] .= variance_values[i]
        end
        variance_matrix += variance_matrix'
        for i in 1:gene_count
            variance_matrix[i, i] -= variance_values[i]
        end
        correction = averages' ./ averages
        correction = triu(correction) + triu(correction, 1)'
        # correction = (correction .+ correction') ./ 2
        grad_matrix = (covariance ./ variance_matrix) .* correction

        # Set all but statistically significant correlation coefficients to zero
        z_alpha = quantile(Normal(), 1-pval/2)
        z_power = quantile(Normal(), power)
        z = exp(2*(z_alpha+z_power) / sqrt(sample_count-3))
        r = (z-1) / (z+1)
        cor_matrix .*= (abs.(cor_matrix) .>= r)

        # Conversion to data frame
        cor_data = hcat(
                    DataFrame(Symbol=filtered_genes),
                    DataFrame(cor_matrix, filtered_genes)
                )
        cor_data = coalesce.(cor_data, 0.0)
        replace!.(eachcol(cor_data), NaN => 0.0)
        grad_data = hcat(
                    DataFrame(Symbol=filtered_genes),
                    DataFrame(grad_matrix, filtered_genes)
                )
        grad_data = coalesce.(grad_data, 0.0)
        replace!.(eachcol(grad_data), NaN => 0.0)

        # Genes that did not correlate with any of the genes were removed
        has_correlation = [any(!=(0.0), row) for row in eachrow(Matrix(cor_data[:, 2:end]))]
        cor_data = cor_data[has_correlation, :]
        grad_data = innerjoin(cor_data[:,[:Symbol]], grad_data, on=:Symbol)

        # alignment
        sort!(cor_data, :Symbol)
        cor_data = cor_data[:, sort(cor_data.Symbol)]
        sort!(grad_data, :Symbol)
        grad_data = grad_data[:, sort(grad_data.Symbol)]

        # Keep 0 between selves.
        for i in 1:ncol(cor_data)
            cor_data[i, i] = 0.0
            grad_data[i, i] = 0.0
        end

        return cor_data, grad_data
    end
    export CGM
    ##### correlation matrix calculation #####

    ##### Laplacian matrix calculation #####
    function LaplacianMatrix(mat::Matrix, normalize_laplacian::Bool, random_walk::Bool)
        d = vec(sum(mat, dims=2))
        degree_matrix = Diagonal(d)
        laplacian = degree_matrix - mat
        if(normalize_laplacian)
            dinvhalf = zeros(float(eltype(mat)), length(d))
            nz = d .> 0
            dinvhalf[nz] .= 1.0 ./ sqrt.(float.(d[nz]))
            scaling = Diagonal(dinvhalf)
            return scaling * laplacian * scaling
        elseif(random_walk)
            dinv = zeros(float(eltype(mat)), length(d))
            nz = d .> 0
            dinv[nz] .= 1.0 ./ float.(d[nz])
            inverse_degree = Diagonal(dinv)
            return inverse_degree * laplacian
        else
            return laplacian
        end
    end
    ##### Laplacian matrix calculation #####

    ##### clustering #####
    function Clustering_Eigen(laplacian::Matrix, max_k::Int64, normalize_laplacian::Bool)
        eigenvalues, eigenvectors, eigen_info = eigsolve(laplacian, max_k+10, :SR, krylovdim=5*max_k)
        eigenvalues = Real.(eigenvalues)
        eigenvectors = Real.(reduce(hcat, eigenvectors)')

        gaps = diff(eigenvalues)
        start_idx = ifelse.(abs(eigenvalues[1]) <= 1e-8, 2, 1)
        k = argmax(@view gaps[start_idx:end]) + start_idx - 1

        embedding = eigenvectors[1:k, :]
        if (normalize_laplacian)
            buf = map(x -> begin
                nrm = sqrt(sum(x .^ 2))
                nrm > 0 ? x ./ nrm : x
            end, eachrow(embedding))
            embedding = reduce(hcat, buf)'
        end

        return Matrix(embedding)
    end
    ##### clustering #####

    ##### SpectralClustering #####
    function Clustering_Main(df::DataFrame, itr::Int64, seed::Int64, pcas::Int64, normalize_laplacian::Bool, random_walk::Bool)
        rng = Random.seed!(seed)

        laplacian = LaplacianMatrix(Matrix(df), normalize_laplacian, random_walk)
        emb = Clustering_Eigen(laplacian, pcas, normalize_laplacian)
        k = size(emb,1)

        # k-means clustering by automatic k-value determination
        if size(emb, 2) < 100
            res = ParallelKMeans.kmeans(Hamerly(), emb, k, max_iters=itr, rng=rng)
        elseif size(emb, 2) > 10000
            res = ParallelKMeans.kmeans(Elkan(), emb, k, max_iters=itr, rng=rng)
        else
            res = ParallelKMeans.kmeans(Yinyang(), emb, k, max_iters=itr, rng=rng)
        end

        return emb, res.assignments
    end
    """
    # arguments
    - cor::DataFrame: dataframe of correlation matrix (return value of CGM())
    - grad::DataFrame: dataframe of gradient matrix (return value of CGM())
    - use_sign::Bool: handling of the sign of the correlation; default: true
        - true -> (1 + cor) / 2
        - false -> | cor |
    - max_cluster_size::Int64: threshold of sub-cluster node number; default: 100
    - max_depth::Int64: Depth of sub-clusters; default: 5
    - pcas::Int64: pca dimention; default: 99
    - itr::Int64: number of trials; default: 300
    - seed::Int64: seed value of random number; default: 42 (Answer to the Ultimate Question of Life, the Universe, and Everything)
    - n_neighbors::Int64: UMAP parameter; default: 40
    - min_dist::Float64: UMAP parameter; default: 0.1
    - normalize_laplacian::Bool: Whether to symmetrically normalize the Laplacian matrix; default: true
    - random_walk::Bool: Whether to random walk normalize the Laplacian matrix; default: false
    # returns
    - clust: cluster number of each gene
    - pos: gene position for drawing network
    - edge_score: edge score for drawing network
    """
    function SpectralClustering(cor::DataFrame, grad::DataFrame;
        use_sign::Bool=true,
        max_cluster_size::Int64=100,
        max_depth::Int64=5,
        pcas::Int64=99,
        itr::Int64=300,
        seed::Int64=42,
        n_neighbors::Int64=40,
        min_dist::Float64=0.1,
        normalize_laplacian::Bool=true,
        random_walk::Bool=false,
    )
        df = use_sign ? ifelse.(cor .!= 0, (1 .+ cor) ./ 2, 0.0) : abs.(cor)
        df .*= exp.(-1 .* abs.(log.(abs.(grad))))
        # Laplacian matrix calculation
        emb, clust = Clustering_Main(df, itr, seed, pcas, normalize_laplacian, random_walk)
        cluster_levels = [clust]
        max_label = maximum(clust); d = 0;
        while ((maximum(map(x -> sum(cluster_levels[d+1] .== x), 1:max_label)) > max_cluster_size) & (d < max_depth))
            append!(cluster_levels, deepcopy([cluster_levels[d+1]]))
            for k in 1:max_label
                in_cluster = (cluster_levels[d+2] .== k)
                subset_df = df[in_cluster, in_cluster]
                if size(subset_df, 2) > max_cluster_size
                    _, subclusters = Clustering_Main(subset_df, itr, seed, pcas, normalize_laplacian, random_walk)
                    subclusters .-= 1
                    subclusters[subclusters .!= 0] .+= max_label
                    subclusters[subclusters .== 0] .= k
                    cluster_levels[d+2][in_cluster] = subclusters
                    max_label = maximum(subclusters)
                end
            end
            d += 1
        end

        if (size(emb, 1) > 2)
            embedding = umap(emb, 2; n_neighbors=n_neighbors, min_dist=min_dist)
        else
            embedding = emb
        end

        return cluster_levels, Matrix(permutedims(embedding)), cor .* exp.(-1 .* abs.(log.(abs.(grad))))
    end
    export SpectralClustering
    ##### SpectralClustering #####

    ##### draw network #####
    """
    # arguments
    - df::DataFrame: dataframe of correlation matrix (return value of CGM())
    - clust::Vector{Int64}: cluster number of each gene (one of return value of SpectralClustering())
    - pos::Matrix: gene position for drawing network (one of return value of SpectralClustering())
    - il::Vector: module number list which you want to draw
    # returns
    - nw: undirected graph
    - pos: node position
    - cnctdf: converted correlation matrix
    - clust: cluster number of each gene in network
    - score: node scores
    """
    function SetNetwork(df::DataFrame, clust::Vector{Int64}, pos::Matrix;
        il::Vector=[],
    )
        ##### preliminaries #####
            # All clusters you want to draw if none are specified.
            if length(il) == 0
                il = sort(unique(clust))
            end
            # Extract genes present in the cluster you want to draw
            selected = (clust .== il[1])
            if length(il) > 1
                for i in 2:length(il)
                    selected .|= (clust .== il[i])
                end
            end
            cnctdf = deepcopy(Matrix(df[selected, selected]))
            gene_list = names(df)[selected]
            connected = vec(any(abs.(cnctdf) .> 1e-12, dims=2))
            cnctdf = cnctdf[connected, connected]
            gene_list = gene_list[connected]
            gene_num = length(gene_list)

            # Convert to upper triangular matrix
            triu!(cnctdf)
            cnctdf = DataFrame(hcat(gene_list,cnctdf), vcat(["Symbol"],gene_list))
            cnctdf = stack(cnctdf, 2:ncol(cnctdf))
            rename!(cnctdf, [:e1,:e2,:cor])
            # Remove correlations in the same gene and duplicate combinations
            ## Correlation coefficients between themselves are set to 0.
            ## The overlapping combinations have a correlation coefficient of zero
            ## due to the conversion to an upper triangular matrix.
            cnctdf = cnctdf[abs.(cnctdf.cor) .> 1e-12, :]
            sort!(cnctdf, :e1)

            # Assign node numbers to genes
            buf = DataFrame(e1=sort(unique(vcat(cnctdf.e1, cnctdf.e2))))
            buf[!, :i1] = collect(1:nrow(buf))
            cnctdf = innerjoin(cnctdf, buf, on=:e1)
            rename!(buf, [:e2,:i2])
            cnctdf = innerjoin(cnctdf, buf, on=:e2)

            # Assign module numbers to genes
            buf = DataFrame(e1=gene_list, m1=clust[selected][connected])
            cnctdf = innerjoin(cnctdf, buf, on=:e1)
            rename!(buf, [:e2,:m2])
            cnctdf = innerjoin(cnctdf, buf, on=:e2)
        ##### preliminaries #####

        ##### Graph Generation #####
            # undirected graph
            nw = SimpleGraph(gene_num)
            for i in 1:nrow(cnctdf)
                add_edge!(nw, cnctdf.i1[i], cnctdf.i2[i])
            end
            # weighted degree by edge value
            score = vec(sum(abs.(Matrix(df[selected, selected][connected, connected])), dims=2))
        ##### Graph Generation #####

        return nw, pos[selected, :][connected, :], cnctdf, clust[selected][connected], score
    end
    export SetNetwork
    """
    # arguments
    - fn: figure save name
    - nw: network graph (one of return value of SetNetwork())
    - pos: node position (one of return value of SetNetwork())
    - cnctdf: converted correlation matrix (one of return value of SetNetwork())
    - clust: cluster number of each gene in network (one of return value of SetNetwork())
    - k: number of clusters
    - node_scores: weight of node
    - node_labels: label of node
    - node_label_size: font size for all node labels (positive, finite, default 4.0)
    - node_color: optional vector of node colors
    - node_scaler: multiple for node diameter adjustment; Default: 100
    - edge_mode: mode of edges to be drawn
      - :ALL -> All edges are drawn (Default)
      - :N -> Only draw edges with negative values
      - :P -> Only draw edges with positive values
    - edge_threshold: Threshold value of edges to be drawn; Default: 0.0
    - edge_scaler: multiple for edge thickness adjustment; Default: 0.1
    - x_size, y_size: Size of the drawing area; Default: 50, 50
    """
    function DrawNetwork(fn::String, nw::SimpleGraph, pos::Matrix, cnctdf::DataFrame, clust::Vector{Int64}, k::Int64;
        node_scores::Vector=[],
        node_labels::Vector=[],
        node_label_size::Real=4.0,
        node_color::Vector=[],
        node_scaler::Int64=100,
        edge_mode::Symbol=:ALL,
        edge_threshold::Float64=0.0,
        edge_scaler::Float64=0.1,
        x_size::Int64=50,
        y_size::Int64=50,
    )
        label_size = Float64(node_label_size)
        if !isfinite(label_size) || label_size <= 0
            throw(ArgumentError("node_label_size must be positive and finite"))
        end
        gene_num = nv(nw)

        # node設計
        if length(node_scores) == 0
            node_scores = repeat([1], gene_num)
        end
        node_sizes = node_scores .* node_scaler
        if length(node_color) == 0
            color_list = range(LCHuv(65,100,15), stop=LCHuv(65,100,375), length=k+1)

            node_color = [color_list[i] for i in clust]
        end
        if length(node_labels) == 0
            node_labels = repeat([""], gene_num)
        end

        # edge設計
        edge_colors = RGBA.(1.0, 0.3, 0.0, cnctdf.cor)
        edge_colors[cnctdf.cor .< 0.0] = RGBA.(0.0, 0.35, 1.0, abs.(cnctdf.cor[cnctdf.cor .< 0.0]))
        hidden_edges = (abs.(cnctdf.cor) .< edge_threshold)
        if edge_mode == :P
            hidden_edges = (cnctdf.cor .< 1*edge_threshold)
        elseif edge_mode == :N
            hidden_edges = (cnctdf.cor .> -1*edge_threshold)
        end
        if sum(hidden_edges) == nrow(cnctdf)
            println("NoEdge")
            return nothing
        else
            edge_colors[hidden_edges] .= RGBA(0.0, 0.0, 0.0, 0.0)
        end
        edge_sizes = abs.(cnctdf.cor)

        fig = GraphPlot.gplot(
            nw, pos[:, 1] .+ minimum(pos[:, 1]), pos[:, 2] .+ minimum(pos[:, 2]);
            nodesize=node_sizes, nodefillc=node_color,
            nodelabel=node_labels, NODELABELSIZE=label_size,
            edgestrokec=edge_colors, edgelinewidth=edge_sizes, EDGELINEWIDTH=edge_scaler,
        )
        Compose.draw(Compose.PNG(fn, x_size*Compose.cm, y_size*Compose.cm), fig)

        return nothing
    end
    export DrawNetwork
    ##### draw network #####

    ##### Correlation of Phenomenon and Modules #####
    """
    # arguments
    - df1::DataFrame: dataframe of gene expression
    - df2::DataFrame: dataframe of Phenomenon
    - clust::Vector{Int64}: cluster number of each gene (one of return value of SpectralClustering())
    - fn::String: fig save name
    - method::Symbol: method of caluclation of correlation coefficient
      - :pearson (default)
      - :spearman
    - padj_method::Symbol: method of p-value adjustment
      - :BH -> Benjamini-Hochberg method is used. (default)
      - :BY -> Benjamini-Yekutieli method is used.
    - thres_adjp::Float64: threshold of adjusted p-value for statistical significance; Default: 0.05
    """
    function CorPhenMod(df1::DataFrame, df2::DataFrame, clust::Vector{Int64}, fn::String;
        method::Symbol=:pearson,
        padj_method::Symbol=:BH,
        thres_adjp::Float64=0.05,
    )
        kuni =  sort(unique(clust))
        knum = length(kuni)

        # 相関とp値計算
        correlations = [[Float64[] for _ in 1:knum] for _ in 1:ncol(df2)]
        p_values = [[Float64[] for _ in 1:knum] for _ in 1:ncol(df2)]
        for k in 1:knum
            buf = df1[clust .== kuni[k], :]
            for i in 1:ncol(df2)
                y = df2[:,i]
                r_each = zeros(nrow(buf))
                p_each = zeros(nrow(buf))
                for j in 1:nrow(buf)
                    x = Array(buf[j,:])
                    if method == :spearman
                        xr = StatsBase.tiedrank(x); yr = StatsBase.tiedrank(y)
                        r_each[j] = cor(xr, yr)
                        p_each[j] = pvalue(CorrelationTest(xr, yr))
                    else
                        r_each[j] = cor(x, y)
                        p_each[j] = pvalue(CorrelationTest(x, y))
                    end
                end
                correlations[i][k] = r_each
                p_values[i][k] = p_each
            end
        end

        # Stouffer法でp値統合
        norm = Normal()
        combined_p = zeros(knum, ncol(df2))
        combined_z = zeros(knum, ncol(df2))
        for (kk, k) in enumerate(1:knum)
            for i in 1:ncol(df2)
                rvec = correlations[i][k]
                pvec = p_values[i][k]
                z = similar(pvec)
                @inbounds for j in eachindex(pvec)
                    pj = clamp(pvec[j], 1e-16, 1.0-1e-16)
                    z[j] = quantile(norm, 1 - pj/2) * sign(rvec[j])
                end
                combined_z[kk, i] = sum(z) / sqrt(length(z))
                combined_p[kk, i] = 2*(1 - cdf(norm, abs(combined_z[kk, i])))
            end
        end
        # 統合pの多重比較補正
        all_comb_p = vec(combined_p)
        mt = padj_method == :BH ? BenjaminiHochberg() :
                padj_method == :BY ? BenjaminiYekutieli() :
                error("Please specify either :BH or :BY for padj_method.")
        adjp = MultipleTesting.adjust(PValues(all_comb_p), mt)
        adjusted_p = reshape(collect(adjp), size(combined_p))

        # 描画
        x = collect(1:ncol(df2))
        y = collect(knum:-1:1)
        f = Figure(size=(ncol(df2)*1000+500, knum*60+50), fontsize=40, figure_padding=(30,50,30,10))
        ax = []
        for i in 1:length(correlations)
            push!(ax, Axis(f[1, i], xgridvisible=false, ygridvisible=false, xticksvisible=false, yticksvisible=false, xticks=collect(-1.0:0.5:1.0), limits=(-1,1,1,nothing)))
            if (i==1)
                ax[1].yticks = (y,[mod(k, 5) == 0 ? "module "*string(k) : "" for k in kuni])
            else
                ax[i].yticklabelsvisible = false
                linkyaxes!(ax[1], ax[i])
            end
            hidespines!(ax[i])
            ax[i].title = names(df2)[i]
            ax[i].titlesize = 80
            for k in 1:length(correlations[1])
                density!(ax[i], convert.(Float64,correlations[i][k]), offset=(knum-k+1), color=:x, colormap=(:bwr,0.4), colorrange=(-1.0,1.0), strokewidth=1, strokecolor=:black)
            end
            for k in 1:length(correlations[1])
                col = adjusted_p[k,i] < thres_adjp ? (:red) : (:black)
                text!(ax[i], 1.0, knum-k+1.5, text=@sprintf("adjp=%.3g",adjusted_p[k,i]), align=(:right, :center), color=col)
            end
        end
        colgap!(f.layout, 100)
        CairoMakie.save(fn, f)
    end
    export CorPhenMod
    ##### Correlation of Phenomenon and Modules #####
end
