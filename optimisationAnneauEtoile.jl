# Arthur SCHORTER
# 12202370

using JuMP
using GLPK
#using CPLEX
using Plots
using MathOptInterface

const MOI = MathOptInterface

const OPTIMAL = MOI.OPTIMAL
const INFEASIBLE = MOI.INFEASIBLE
const UNBOUNDED = MOI.DUAL_INFEASIBLE;

# Lit le fichier en entrée, et renvoie une matrice qui contient les coordonnées de chaque points.
function lectureFichier(name)
    points = zeros(Int, 48, 2)

    open(name, "r") do file
        for i in 1:4
            line = readline(file)
        end

        triplet = split(line, ":")
        dimension = parse(Int, strip(triplet[2]))
        points = zeros(Int, dimension, 2)

        for i in 1:2
            line = readline(file)
        end
        
        nb = 1
        line = readline(file)
        while line != "EOF"
            triplet = split(line)
            points[nb,1] = parse(Int, triplet[2])
            points[nb,2] = parse(Int, triplet[3])
            nb = nb + 1

            line = readline(file)
        end

    end

    return points

end





# Affiche et créer dans le repertoire un graphique representant la solution (les stations, les villes, le metro).
# depuis les arguments : x[n,n] : solution du tsp, y[n,n] : solution du p-médian
function afficheSolution(x, y, n, result, coord_points, points_medians, file_name, title_prefix)

    gr()

    graphe = scatter(label=false, title = title_prefix * string(round(result)) )

    points_non_medians = setdiff(1:n, points_medians)

    scatter!(graphe, coord_points[points_medians,1], coord_points[points_medians,2], color=:green, markersize = 5, label="Stations")
    scatter!(graphe, coord_points[points_non_medians,1], coord_points[points_non_medians,2], color=:blue, label="Villes")

    for i in 1:n
        for j in 1:n
            if value(y[i,j]) > 0.5
                plot!(graphe, [coord_points[i,1], coord_points[j,1]], [coord_points[i,2], coord_points[j,2]], color=:red, lw=1, label=false)
            end
            if value(x[i,j]) > 0.5
                plot!(graphe, [coord_points[i,1], coord_points[j,1]], [coord_points[i,2], coord_points[j,2]], color=:green, lw=2, label=false)
                
            end
        end
    end

    gui()

    display(graphe)
    savefig(graphe, file_name)
end





### Methode metaheuristique qui calcule et affiche la solution du RingStar. Elle réalise dabord un glouton pour le p-méian, un plus prohe voisin pour le TSP.
### Ensuite elle améliore itérativement les 2 solution précédentes en faisant dabord une inversion entre un sommets median et non median, puis elle applique
### 2-OPT Si le cout est meilleur, on garde les changements. On continue d'itérer jusqu'à atteindre 1000 itérations.
function metaHeuristique(file_name, p)

    start_time = time()

    coord_points = lectureFichier(file_name)

    n = size(coord_points, 1)
    
    distance_points = zeros(Float64, n, n)

    x = zeros(Int, n, n)

    for i in 1:n
        for j in 1:n
            distance_points[i,j] = sqrt((coord_points[i,1] - coord_points[j,1])^2 +  (coord_points[i,2] - coord_points[j,2])^2)
        end
    end


    y, points_medians, value1 = pmedianGlouton(coord_points, p)

    cycle, value2 = tspPlusProcheVoisin(coord_points[points_medians, :])

    value = value1 + value2

    for k in 1:length(cycle)
        i = points_medians[cycle[k]]
        j = points_medians[cycle[mod1(k+1, length(cycle))]]
        x[i,j] = 1
    end

    x, y, points_medians, value = ameliorationMetaHeuristique(x, y, coord_points, points_medians, 1000)

    exe_time = time() - start_time
    println("Temps d'execution : ", round(exe_time, digits = 3), " s")

    afficheSolution(x, y, n, value, coord_points, points_medians, "./solutionMetaheuristique_" * file_name * ".png", "(" * file_name * ") Solution Metaheuristique : ")

end





# Fonction annexe de "metaHeuristique" qui s'occupe uniquement de la partie de l'amélioration d'une solution du ringStar. Elle essaie de l'ameliorer nb_iteration
# fois. Elle fait dabord un echange entre un sommet median et non median, puis elle applique 2-OPT. Si le cout est inférieur au cout optimal, on
# sauvegarde x, y, le cout et les sommets medians (bien que ces derniers)
function ameliorationMetaHeuristique(x, y, coord_points, medians, nb_iteration)

    n = size(coord_points, 1)
    p = length(medians)

    xOpti = copy(x)
    yOpti = copy(y)
    mediansOpti = copy(medians)
    costOpti = sum( sum( y .* matriceDesDistances(coord_points))) + sum( sum( x .* matriceDesDistances(coord_points)))

    for it in 1:nb_iteration
        # p-median
        i_med = rand(1:p)
        non_med = rand(setdiff(1:n, medians))
        new_medians = copy(medians)
        med = new_medians[i_med]
        new_medians[i_med] = non_med

        new_y = affecteMedianPourPoints(coord_points, new_medians)
        new_x = affecteX(med, non_med, xOpti, n)                                             
        cost_y = sum( sum( new_y .* matriceDesDistances(coord_points)))

        # tsp
        new_x, new_medians = deuxOptTSP(coord_points[new_medians, :], new_medians, new_x, n)
        cost_x = sum( sum( new_x .* matriceDesDistances(coord_points)))

        new_cost = cost_y + cost_x
        if new_cost < costOpti
            costOpti = new_cost
            xOpti = new_x
            yOpti = new_y
            mediansOpti = new_medians
            medians = new_medians # pas obliger

        end
    end

    return xOpti, yOpti, mediansOpti, costOpti

end



# Elle prend en paramètre une solution du TSP, son role est de lui appliquer 2-OPT qui va intervertir les sommets 2 par 2 et ainsi ameliorer le cout.
function deuxOptTSP(coord_points_median, medians, x, n) 
    p = length(medians)
    x = copy(x)
    cycle = Int[]
    push!(cycle, 1)

    while length(cycle) < p
        i = cycle[end]
        j = findfirst(k -> x[medians[i], medians[k]] == 1, 1:p)
        j == nothing && error("Problème de l'amélioration du TSP (MH) : sommet sans successeur")
        push!(cycle, j)
    end

    function dist(a,b)
        sqrt((coord_points_median[a,1] - coord_points_median[b,1])^2 + (coord_points_median[a,2] - coord_points_median[b,2])^2)
    end

    improved = true
    while improved
        improved = false
        for i in 1:p-2
            for j in i+2:p
                a = cycle[i]
                b = cycle[i+1]
                c = cycle[j]
                d = cycle[mod1(j+1,p)]

                if dist(a,c) + dist(b,d) < dist(a,b) + dist(c,d)
                    cycle[i+1:j] = reverse(cycle[i+1:j])
                    improved = true
                end
            end
        end
    end

    new_medians = medians[cycle]

    x_new = zeros(Int,n,n)
    for k in 1:p
        i = medians[cycle[k]]
        j = medians[cycle[mod1(k+1,p)]]
        x_new[i,j] = 1
    end

    return x_new, new_medians
end



# Elle prend en paramètre les coordonnées de n points, elle renvoie une matrice (n*n) de la distance entre chaque points
function matriceDesDistances(coord_points)

    n = size(coord_points,1)
    Mat = zeros(Float64,n,n)

    for i in 1:n
        for j in 1:n
            Mat[i,j] = sqrt((coord_points[i,1] - coord_points[j,1])^2 + (coord_points[i,2] - coord_points[j,2])^2)
        end
    end

    return Mat
end



# Prend en paramètre les coordonnées des n points, la liste des points médians. Elle affecte aux n points leur point médian
# correspondant. Elle renvoie la matrice y qui traduit quel point à qui pour médian.
function affecteMedianPourPoints(coord_points, medians) # DELTA

    n = size(coord_points,1)
    y = zeros(Int,n,n)

    for i in 1:n
        best = medians[1]
        dmin = Inf

        for m in medians
            d = sqrt((coord_points[i,1] - coord_points[m,1])^2 + (coord_points[i,2] - coord_points[m,2])^2)
            if d < dmin
                dmin = d
                best = m
            end
        end

        y[i,best] = 1
    end

    return y
end



# Prend en parametre x, la matrice du cycle tsp. Son role est d'actualiser x sachant qu'on a echanger les points old_med et new_med.
function affecteX(old_med, new_med, x, n)

    x_new = copy(x)

    pred = 0
    succ = 0
    for i in 1:n
        if x_new[old_med, i] == 1
            succ = i
            x_new[old_med, i] = 0
        end
        if x_new[i, old_med] == 1
            pred = i
            x_new[i, old_med] = 0
        end
    end

    x_new[new_med, succ] = 1
    x_new[pred, new_med] = 1

    return x_new

end



# Resoud le TSP avec la methode du plus proche voisin. Renvoie le cycle dans un tableau et le cout. On ne renvoie pas x, car
# dans tout les cas sa taille n'est pas adaptée à la taille des données du problème ringStar
function tspPlusProcheVoisin(coord_points)

    p = size(coord_points, 1)

    distance_points = zeros(Float64, p, p)

    for i in 1:p
        for j in 1:p
            distance_points[i,j] = sqrt((coord_points[i,1] - coord_points[j,1])^2 +  (coord_points[i,2] - coord_points[j,2])^2)
        end
    end

    visited = falses(p)

    cycle = Int[]

    current = 1

    value = 0

    push!(cycle, current)
    visited[current] = true
    
    for i in 2:p
        next_point = 0
        distance_min = Inf
        for j in 1:p
            if visited[j] == false && distance_points[current, j] < distance_min
                distance_min = distance_points[current, j]
                next_point = j

            end
        end

        push!(cycle, next_point)
        visited[next_point] = true
        current = next_point
        value = value + distance_min
    end

    value = value + distance_points[cycle[end], cycle[1]]

    return cycle, value

end



# Resoud le p-médian avec la méthode du Glouton. On divise le plan en rectangle, on choisie les sommets les plus centraux.
# Renvoie les médians, le cout et y, la matrice qui associe a chaque point, un médian.
function pmedianGlouton(coord_points, p)

    n = size(coord_points, 1)

    distance_points = zeros(Float64, n, n)

    medians = Int[]

    yMat = zeros(Int, n, n)

    value = 0

    for i in 1:n
        for j in 1:n
            distance_points[i,j] = sqrt((coord_points[i,1] - coord_points[j,1])^2 +  (coord_points[i,2] - coord_points[j,2])^2)
        end
    end

    xmax = maximum(coord_points[:,1])
    xmin = minimum(coord_points[:,1])
    ymax = maximum(coord_points[:,2])
    ymin = minimum(coord_points[:,2])

    q = ceil(sqrt(p))

    dx_q = (xmax - xmin) / q
    dy_q = (ymax - ymin) / q

    # On parcoure les rectangles
    for i in 0:q-1
        for j in 0:q-1
            distance_min = Inf
            point_distance_min = 0

            xcenter = xmin + (i + 0.5) * dx_q
            ycenter = ymin + (j + 0.5) * dy_q

            for ind_point in 1:n
                x = coord_points[ind_point, 1]
                y = coord_points[ind_point, 2]


                if (xmin + i*dx_q <= x <= xmin + (i+1)*dx_q) && (ymin + j*dy_q <= y <= ymin + (j+1)*dy_q) #ATTENTION AU SIGNE = OU <=
                    distance = sqrt((x - xcenter)^2 + (y - ycenter)^2)
                    
                    if distance < distance_min
                        distance_min = distance
                        point_distance_min = ind_point
                    end
                end
            end

            if point_distance_min != 0
                push!(medians, point_distance_min)
            end
        end
    end


    # cas ou on trouve trop de points médians
    while length(medians) > p
        i_candidate = 1
        j_candidate = 2
        distance_min = Inf
        
        for i in 1:length(medians)
            for j in 1:length(medians)
                distance = sqrt((coord_points[medians[i],1] - coord_points[medians[j],1])^2 + (coord_points[medians[i],2] - coord_points[medians[j],2])^2)
                
                if distance < distance_min
                    distance_min = distance
                    i_candidate = i
                    j_candidate = j
                end
            end
        end

        deleteat!(medians, j_candidate)
    end

    # cas ou on trouve pas assez de points médians
    if length(medians) < p
        for point in setdiff(1:n, medians)
            push!(medians, point)
            if length(medians) == p
                break
            end
        end
    end

    # affectation d'un median pour chaque point
    for i in 1:n
        distance_min = Inf
        point_distance_min = medians[1]

        for m in medians
            distance = sqrt((coord_points[i,1] - coord_points[m,1])^2 + (coord_points[i,2] - coord_points[m,2])^2)

            if distance < distance_min
                distance_min = distance
                point_distance_min = m
            end
        end

        value = value + distance_min
        yMat[i, point_distance_min] = 1
    end

    return yMat, medians, value

end





### Methode heuristique qui calcule et affiche la solution du RingStar. Elle résoud dabord le PL du p-médian, ensuite elle
### résoud le PL du TSP. Cette solution n'est évidemment pas optimale car elle n'améliore les 2 problèmes en simultané.
function heuristique(file_name, p)

    start_time = time()

    coord_points = lectureFichier(file_name)

    n = size(coord_points, 1)
    
    distance_points = zeros(Float64, n, n)

    points_medians = zeros(Int, p)

    distance_points_medians = zeros(Float64, p, p)

    xBis = zeros(Int, n, n)

    for i in 1:n
        for j in 1:n
            distance_points[i,j] = sqrt((coord_points[i,1] - coord_points[j,1])^2 +  (coord_points[i,2] - coord_points[j,2])^2)
        end
    end




    # p-médian #
    model1 = Model(GLPK.Optimizer)      

    @variable(model1, y[1:n,1:n], Bin)

    @objective(model1, Min, sum( (y[i,j] * distance_points[i,j]) for i in 1:n for j in 1:n))

    @constraint(model1, y[1,1] == 1) # (le premier point est médian)

    @constraint(model1, sum(y[i,i] for i in 1:n) == p) # (1)

    for i in 1:n
        @constraint(model1, sum(y[i,j] for j in 1:n) == 1) # (2)
        for j in 1:n
            @constraint(model1, y[i,j] <= y[j,j]) # (3)
        end
    end



    # recherche de la solution
    optimize!(model1)
    status1 = termination_status(model1)

    if status1 != OPTIMAL
        return status1, 0
    end


    # affichage solution (terminal)
    nb = 1
    for i in 1:n
        if value(y[i,i]) == 1
            #println("le sommet ", i, " est médian")
            points_medians[nb] = i
            nb = nb + 1
        end
    end

    for i in 1:length(points_medians)
        for j in 1:length(points_medians)
            distance_points_medians[i,j] = distance_points[points_medians[i], points_medians[j]]
        end
    end




    # voyageur de commerce (flot agrégé) #
    model2 = Model(GLPK.Optimizer)

    @variable(model2, x[1:p,1:p], Bin)

    @variable(model2, f[1:p,1:p] >= 0)

    @objective(model2, Min, sum( (x[i,j] * distance_points_medians[i,j]) for i in 1:p for j in 1:p) )

        # contraintes de dégré
    for i in 1:p
        @constraint(model2, sum( x[i,j] for j in 1:p ) == 1)
    end

    for j in 1:p
        @constraint(model2, sum( x[i,j] for i in 1:p ) == 1)
    end

        # contraintes de flot
    @constraint(model2, sum( f[1,j] for j in 1:p ) - sum( f[j,1] for j in 1:p ) == p - 1)

    for i in 2:p
        @constraint(model2, sum( f[j,i] for j in 1:p ) - sum( f[i,j] for j in 1:p ) == 1)
    end

        # contraintes de couplage flot / arcs
    for i in 1:p
        for j in 1:p
            @constraint(model2, f[i,j] <= (p - 1) * x[i,j])
        end
    end

        # contrainte de boucle
    for i in 1:p
        @constraint(model2, x[i,i] == 0)
    end

    for i in 1:p
        @constraint(model2, f[i,i] == 0)
    end



    # recherche de la solution
    optimize!(model2)
    status2 = termination_status(model2)

    if status2 != OPTIMAL
        return status2, 0
    end


    # transforme x en taille (n,n)
    i_pm = 1
    for pm in points_medians
        for j in 1:p
            if value(x[i_pm, j]) == 1
                xBis[pm, points_medians[j]] = 1
                i_pm = i_pm + 1
                break
            end
        end
    end
            
    exe_time = time() - start_time
    println("Temps d'execution : ", round(exe_time, digits = 3), " s")

    afficheSolution(xBis, y, n, objective_value(model1) + objective_value(model2), coord_points, points_medians, "./solutionHeuristique_" * file_name * ".png", "(" * file_name * ") Solution Heuristique : ")

end





### Methode compacte (optimale) qui calcule et affiche la solution du RingStar. Elle resoud le PL compact donné dans le sujet.
### Elle est bien plus rapide si on utilise Cplex, autrement pour GLPK, l'attente deviens longue pour p >= 4.
function compacte(file_name, p)

    start_time = time()

    coord_points = lectureFichier(file_name)

    n = size(coord_points, 1)

    distance_points = zeros(Float64, n, n)

    points_medians = zeros(Int, p)

    for i in 1:n
        for j in 1:n
            distance_points[i,j] = sqrt((coord_points[i,1] - coord_points[j,1])^2 +  (coord_points[i,2] - coord_points[j,2])^2)
        end
    end

    model = Model(GLPK.Optimizer)

    #model = Model(CPLEX.Optimizer)
    #set_silent(model)

    set_time_limit_sec(model, 40)

    @variable(model, x[1:n,1:n], Bin)

    @variable(model, y[1:n,1:n], Bin)

    @variable(model, 0 <= z[1:n,1:n] <= p - 1)

    @objective(model, Min, sum( x[i,j] * distance_points[i,j] for i in 1:n for j in 1:n ) + sum( y[i,j] * distance_points[i,j] for i in 1:n for j in 1:n ))

    @constraint(model, sum( y[i,i] for i in 1:n ) == p) # (1)

    for i in 1:n                                            #
        @constraint(model, sum( y[i,j] for j in 1:n ) == 1) # (2)
    end                                                     #

    for i in 1:n                                 #
        for j in 1:n                             #
            @constraint(model, y[i,j] <= y[j,j]) # (3)
        end                                      #
    end                                          #

    for i in 1:n                                                                     #
        @constraint(model, sum( x[i,j] + x[j,i] for j in 1:n if j != i) == 2*y[i,i]) # (4)
    end                                                                              #

    @constraint(model, sum( z[1,j] for j in 2:n ) == p - 1) # (5)

    for i in 2:n                                                                                                  #
        @constraint(model, sum( z[j,i] for j in 1:n if j != i ) == sum( z[i,j] for j in 2:n if j != i ) + y[i,i]) # (6)
    end                                                                                                           #

    for i in 1:n
        for j in 2:n
            if j != i
                @constraint(model, z[i, j] <= (p - 1) * x[i, j])         #
                #@constraint(model, z[i,j] + z[j,i] <= (p - 1) * x[i,j]) # (7)
            end
        end
    end

    # contraintes basiques
    @constraint(model, y[1,1] == 1) # (le premier point est médian)

    for j in 2:n
        @constraint(model, y[1,j] == 0)
    end

    for i in 1:n
        @constraint(model, x[i,i] == 0) # (pas de boucles)
        @constraint(model, z[i,i] == 0) # ENELEVE SI OK
    end


    # recherche de la solution
    optimize!(model)

    status = termination_status(model)

    if status == TIME_LIMIT
        println("Durée limite atteinte, tentative d'affichage de la solution :")
    elseif status == INFEASIBLE
        println("Le problème est infesable")
    end


    nb = 1
    for i in 1:n
        if value(y[i,i]) == 1
            points_medians[nb] = i
            nb = nb + 1
        end
    end


    exe_time = time() - start_time
    println("Temps d'execution : ", round(exe_time, digits = 3), " s")

    afficheSolution(x, y, n, objective_value(model), coord_points, points_medians, "./solutionOptimale_" * file_name * ".png", "(" * file_name * ") Solution Optimale : ")

end









# Fonction main qui est appelée au make run. Elle propose a l'utilisateur d'écrire le nom du fichier tsp a lire,
# le nombre de stations, et de dire quelle méthode utiliser.
function main()
    
    while true
        # On choisie le fichier
        print("Nom du fichier .tsp (ex: att48.tsp) : ")
        file = readline()
        
        # Choix du nombre de stations (points médians)
        print("Nombre de stations (p) : ")
        p_input = readline()
        p = parse(Int, p_input)

        # Choix de la méthode
        println("\nSaisissez le numéro de la méthode (1, 2, 3):")
        println("1. Heuristique (PL p-médian puis PL TSP)")
        println("2. Métaheuristique (inverse 2 points puis 2-OPT)")
        println("3. Formulation Compacte (Optimale)")
        choix = readline()

        println("\n--- Recherche de la solution ---\n")

        if choix == "1"
            heuristique(file, p)
        elseif choix == "2"
            metaHeuristique(file, p)
        elseif choix == "3"
            compacte(file, p)
        else
            println("Choix invalide.")
        end

        println()

    end
end


main()